"""Analysis of the FinaleDB (Snyder et al. 2016) cfDNA COSMIC screen.

Inputs (ROOT): cohort.tsv, results/b*.counts.parquet (per run x VCRS reads, from extract_from_bus.py),
cmc_v104_annotation.parquet, adapter_vcrs.txt, results/timing.tsv, results/b*.run_info.txt.
Outputs (ROOT/analysis): per-sample table, calibration table, association table, summary.json.

Calibration (germline detection as an internal truth set). In cfDNA from people without a matched tumor,
almost every catalog match at a common population variant is germline. For each sample s, the read count
at a VCRS for a variant carried with dosage g in {0,1,2} is modeled as NegBin(mean = mu_s * g / 2, size = r_s).
mu_s and r_s are fit by maximum likelihood on near-fixed variants only (gnomAD AF >= 0.95, autosomal,
genotype mixture weighted by Hardy-Weinberg at the variant's AF). The fitted model then predicts, without
further fitting, the probability of detecting (>= 1 read) every other variant from its gnomAD AF:
    P_s(p) = sum_g HWE(g | p) * (1 - NB(0; mu_s g / 2, r_s)),
with the call threshold m_s = max(1, ceil(0.1 mu_s)) reads, which is compared with the observed detection rate in AF bins never used for fitting (AF < 0.95).
A pooled-plasma dosage model (dosage = AF) is implemented (pooled=True) but rejected by the data for BH01,
so every run is modeled as one diploid individual.

Association (GWAS-style, per tissue): for each variant, the number of samples of one cancer type with
>= 1 read is compared with the number expected from germline frequency and each sample's depth,
sum_s c_i * P_s(p_i), where c_i = (O_rest + 0.5) / (E_rest + 0.5) recalibrates each variant on all other
samples (absorbing variant-specific detectability and AF mismatch). The upper-tail Poisson-binomial
p-value is computed exactly.

usage: python 05_analyze.py ROOT
"""
import glob, json, os, re, sys
import numpy as np
import pandas as pd
from scipy import optimize, stats

ROOT = sys.argv[1]
OUT = f"{ROOT}/analysis"; os.makedirs(OUT, exist_ok=True)
AUTOSOMES = {str(i) for i in range(1, 23)}

cohort = pd.read_csv(f"{ROOT}/cohort.tsv", sep="\t")
files = sorted(glob.glob(f"{ROOT}/results/b*.counts.parquet"))
counts = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
done_runs = set(counts.run_accession)
cohort["screened"] = cohort.run_accession.isin(done_runs)
print(f"batches: {len(files)} | runs with counts: {len(done_runs)} / {len(cohort)}")

adapter = set(open(f"{ROOT}/adapter_vcrs.txt").read().split())
counts = counts[~counts.variant.isin(adapter)]

ann = pd.read_parquet(f"{ROOT}/cmc_v104_annotation.parquet",
                      columns=["header", "seq_id", "GENE_NAME", "CGC_TIER", "Mutation AA", "Mutation Description AA",
                               "COSMIC_SAMPLE_MUTATED", "gnomad_af", "GNOMAD_GENOMES_NFE_AF", "in_gnomad", "ONC_TSG"])
t2g = pd.read_csv(glob.glob(f"{ROOT}/vk_ref_*/vcrs_t2g.txt")[0], sep="\t", header=None, usecols=[0], names=["vcrs"])
single = t2g[~t2g.vcrs.str.contains(";") & ~t2g.vcrs.isin(adapter)]
univ = single.merge(ann, left_on="vcrs", right_on="header", how="left")
univ["chrom"] = univ.vcrs.str.split(":").str[0]
univ["pos"] = pd.to_numeric(univ.vcrs.str.extract(r":g\.(\d+)")[0], errors="coerce")
univ["vtype"] = np.where(univ.vcrs.str.contains(r"\d[ACGT]>[ACGT]$"), "SNV", "indel/other")
print(f"single-variant VCRSs: {len(univ):,}; in gnomAD: {univ.in_gnomad.sum():,}")

# ---------------- per-sample summary ----------------
cohort["pairs"] = cohort.read_pairs
cohort["mean_mate_len"] = cohort.base_count / cohort.read_pairs / 2
# depth per mate file over the genome (both mates summed), Mb-level approximation
cohort["coverage_x"] = cohort.base_count / 3.1e9
samp = counts.groupby("run_accession").agg(vcrs_detected=("variant", "size"), vcrs_reads=("reads", "sum"),
                                            vcrs_ge2=("min_fragments", lambda x: int((x >= 2).sum()))).reset_index()
cohort = cohort.merge(samp, on="run_accession", how="left")
# Every run is modeled as one diploid individual. (A pooled-plasma dosage model, dosage = AF, was tested
# for BH01 and rejected: its detection curve matches the individual IH01 at equal depth, e.g. 0.26 vs 0.25
# detected at AF 0.1-0.2, where a pool would give 0.65.)
cohort["pooled"] = False

# dense count matrix over the calibration universe (autosomal SNVs in gnomAD)
cal = univ[univ.chrom.isin(AUTOSOMES) & univ.in_gnomad & (univ.vtype == "SNV")].copy()
cal = cal[cal.gnomad_af.between(0, 1)]
runs = cohort.loc[cohort.screened, "run_accession"].tolist()
vidx = pd.Series(np.arange(len(cal)), index=cal.vcrs.values)
ridx = pd.Series(np.arange(len(runs)), index=runs)
sub = counts[counts.variant.isin(vidx.index) & counts.run_accession.isin(ridx.index)]
X = np.zeros((len(runs), len(cal)), dtype=np.int32)
X[ridx[sub.run_accession].values, vidx[sub.variant].values] = sub.reads.values
p = cal.gnomad_af.values


def nb_logpmf(x, mean, size):
    mean = np.maximum(mean, 1e-12)
    return (stats.nbinom.logpmf(x, size, size / (size + mean)))


def nb_sf(m, mean, size):
    """P(NB >= m)."""
    return 1 - stats.nbinom.cdf(m - 1, size, size / (size + np.maximum(mean, 1e-12)))


def fit_sample(x, p, pooled, pi_fixed=None):
    """ML fit on near-fixed variants of a zero-inflated NB: a locus is detectable with probability pi
    (k-mer dropout, e.g. a second nearby variant), and its count is NegBin(mu * dosage, size), dosage =
    g/2 with g ~ HWE(p) (individual) or dosage = p (pooled plasma). Returns (mu, size, pi)."""
    if pooled:
        comps = lambda mu, size: [(np.zeros_like(p), nb_logpmf(x, mu * p, size))]
    else:
        def comps(mu, size):
            return [(np.log((1 - p) ** 2 + 1e-300), np.where(x == 0, 0.0, -np.inf)),
                    (np.log(2 * p * (1 - p) + 1e-300), nb_logpmf(x, mu * 0.5, size)),
                    (np.log(p ** 2 + 1e-300), nb_logpmf(x, mu, size))]
    def nll(th):
        mu, size = np.exp(th[:2])
        pi = pi_fixed if pi_fixed is not None else 1 / (1 + np.exp(-th[2]))
        Ldet = np.logaddexp.reduce(np.stack([w + l for w, l in comps(mu, size)]), axis=0)
        L = np.logaddexp(np.log(pi) + Ldet, np.where(x == 0, np.log(1 - pi + 1e-300), -np.inf))
        return -L.sum()
    th0 = [np.log(max(x.mean(), 0.05)), np.log(2.0)] + ([] if pi_fixed is not None else [3.0])
    r = optimize.minimize(nll, th0, method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-5, "maxiter": 4000})
    mu, size = np.exp(r.x[:2])
    return mu, size, (pi_fixed if pi_fixed is not None else 1 / (1 + np.exp(-r.x[2])))


def p_detect(mu, size, pi, p, pooled, m):
    """Germline P(reads >= m) at a variant of AF p."""
    if pooled:
        return pi * nb_sf(m, mu * p, size)
    return pi * (2 * p * (1 - p) * nb_sf(m, mu * 0.5, size) + p ** 2 * nb_sf(m, mu, size))


fixed = p >= 0.95
pooled_of = cohort.set_index("run_accession").pooled
free = {r: fit_sample(X[i, fixed], p[fixed], bool(pooled_of[r])) for i, r in enumerate(runs)}
deep = [v[2] for v in free.values() if v[0] >= 20]
PI = float(np.median(deep)) if deep else 1.0        # locus detectability: identifiable only at depth; shared
fits = []
for i, r in enumerate(runs):
    mu, size, _ = fit_sample(X[i, fixed], p[fixed], bool(pooled_of[r]), pi_fixed=PI)
    fits.append({"run_accession": r, "mu": mu, "nb_size": size, "pi": PI, "pi_free": free[r][2],
                 "min_reads": int(max(1, np.ceil(0.1 * mu)))})     # depth-aware call threshold
fits = pd.DataFrame(fits)
cohort = cohort.merge(fits, on="run_accession", how="left")
coh = cohort.set_index("run_accession")
MS = coh.loc[runs, "min_reads"].values
print(f"locus detectability pi = {PI:.4f} (median over {len(deep)} samples with mu >= 20)")

# error floor: fraction of catalog SNVs absent from gnomAD that reach the call threshold in each sample
absent = univ[univ.chrom.isin(AUTOSOMES) & ~univ.in_gnomad & (univ.vtype == "SNV")]
ab = counts[counts.variant.isin(set(absent.vcrs))].merge(cohort[["run_accession", "min_reads"]], on="run_accession")
cohort = cohort.merge(ab.groupby("run_accession").agg(
    absent_ge1=("reads", lambda x: int((x >= 1).sum())),
    absent_called=("reads", lambda x: 0)).reset_index(), on="run_accession", how="left")
called = ab[ab.reads >= ab.min_reads].groupby("run_accession").size()
cohort["absent_called"] = cohort.run_accession.map(called).fillna(0)
cohort["absent_rate_ge1"] = cohort.absent_ge1 / len(absent)
cohort["absent_rate"] = cohort.absent_called / len(absent)          # floor at the sample's threshold
coh = cohort.set_index("run_accession")
EPS = coh.loc[runs, "absent_rate"].fillna(0).values

# detection-rate calibration in AF bins (bins below 0.95 are never used for fitting)
bins = [0, 1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.03, 0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.95, 1.0001]
cal["afbin"] = pd.cut(cal.gnomad_af, bins, right=False, labels=False)
groups = cal.groupby("afbin").indices
rows = []
for i, r in enumerate(runs):
    c = coh.loc[r]
    pred = p_detect(c.mu, c.nb_size, c.pi, p, bool(c.pooled), int(c.min_reads))
    det = X[i] >= c.min_reads
    for b, g in groups.items():
        pg = pred[g].mean()
        rows.append({"run_accession": r, "afbin": int(b), "af_lo": bins[int(b)], "af_hi": bins[int(b) + 1],
                     "af_mean": p[g].mean(), "n_variants": len(g), "observed": det[g].mean(),
                     "predicted_germline": pg, "predicted": pg + (1 - pg) * EPS[i],
                     "fit_set": bool(bins[int(b)] >= 0.95)})
calib = pd.DataFrame(rows).merge(cohort[["run_accession", "sample", "group", "disease", "coverage_x", "mu", "min_reads", "pooled"]], on="run_accession")
calib.to_csv(f"{OUT}/calibration.tsv", sep="\t", index=False)
test = calib[~calib.fit_set & (calib.n_variants >= 50) & (calib.af_lo >= 0.01)]   # held out, germline regime
calib_stats = {"pearson_r": float(np.corrcoef(test.observed, test.predicted_germline)[0, 1]),
               "mean_abs_error": float(np.average((test.observed - test.predicted_germline).abs(), weights=test.n_variants)),
               "median_rel_error": float(((test.observed - test.predicted_germline).abs() / test.predicted_germline).median()),
               "slope_through_origin": float((test.observed * test.predicted_germline).sum() / (test.predicted_germline ** 2).sum()),
               "n_points": int(len(test)), "locus_detectability_pi": PI}
print("calibration on held-out AF bins:", calib_stats)

# ---------------- association: driver-hotspot scan per cancer type ----------------
# A genome-wide, variant-level scan is not informative here: 8-9 runs per cancer type, most at < 1x, and the
# germline-expectation null is confounded by library type/depth and by common SNPs missing from the CMC
# gnomAD columns. The scan is therefore restricted to a pre-specified panel of recurrent somatic hotspots and
# uses an empirical, per-run error rate measured on the rest of the catalog.
def poibin_sf(k, probs):
    """P(S >= k), S = sum of independent Bernoulli(probs) (exact DP)."""
    dp = np.zeros(len(probs) + 1); dp[0] = 1
    for q in probs:
        dp[1:] = dp[1:] * (1 - q) + dp[:-1] * q; dp[0] *= (1 - q)
    return float(dp[k:].sum())

MIN_FRAG, HOT_MIN_COSMIC = 2, 20
cc = counts[counts.run_accession.isin(ridx.index)].merge(cohort[["run_accession", "min_reads", "group"]], on="run_accession")
cc["call"] = (cc.min_fragments >= MIN_FRAG) & (cc.reads >= cc.min_reads)     # >= 2 supporting fragments (max over mates)
pon = set(cc[cc.call & cc.group.ne("Cancer")].variant)                         # panel of normals: 12 non-cancer runs
somatic_univ = univ[~univ.in_gnomad.fillna(False).astype(bool) & ~univ.vcrs.isin(pon)]
called = cc[cc.call & cc.variant.isin(set(somatic_univ.vcrs))]
ERR = called.groupby("run_accession").size().reindex(runs, fill_value=0).values / len(somatic_univ)   # per-run rate
hot = somatic_univ[(somatic_univ.COSMIC_SAMPLE_MUTATED >= HOT_MIN_COSMIC)
                   & somatic_univ.CGC_TIER.astype(str).str.startswith("1")
                   & ~somatic_univ["Mutation Description AA"].astype(str).str.contains("silent|Unknown", case=False)].copy()
hot["gene"] = hot.GENE_NAME.astype(str).str.split("_").str[0]
hcalls = called[called.variant.isin(set(hot.vcrs))].merge(hot[["vcrs", "gene", "Mutation AA", "COSMIC_SAMPLE_MUTATED", "chrom", "pos"]],
                                                         left_on="variant", right_on="vcrs").drop(columns="vcrs")
hcalls = hcalls.merge(cohort[["run_accession", "sample", "disease"]], on="run_accession")
hcalls.to_csv(f"{OUT}/hotspot_calls.tsv", sep="\t", index=False)
gene_tab = hot.groupby("gene").agg(n_var=("vcrs", "size"), chrom=("chrom", "first"), pos=("pos", "median"))
genes = gene_tab.index.to_numpy()
gi = pd.Series(np.arange(len(genes)), index=genes)
H = np.zeros((len(genes), len(runs)), dtype=bool)                                # gene x run: any hotspot called
H[gi[hcalls.gene].values, ridx[hcalls.run_accession].values] = True
Q = 1 - np.power(1 - ERR[None, :], gene_tab.n_var.values[:, None])               # per-run null P(gene carrier)
disease = coh.loc[runs, "disease"].values
tissues = cohort[cohort.screened & cohort.group.eq("Cancer")].disease.value_counts()
tissues = tissues[tissues >= 5].index.tolist()

def scan(labels):
    res = []
    for t in tissues:
        inT = labels == t
        O, O_R, E_R = H[:, inT].sum(1), H[:, ~inT].sum(1), Q[:, ~inT].sum(1)
        c = (O_R + 0.5) / (E_R + 0.5)                       # gene-specific excess (germline, mappability) from other runs
        PT = np.clip(Q[:, inT] * c[:, None], 1e-12, 1 - 1e-9)
        pv = np.array([poibin_sf(int(o), PT[i]) if o > 0 else 1.0 for i, o in enumerate(O)])
        res.append(pd.DataFrame({"tissue": t, "gene": genes, "O": O, "E": PT.sum(1), "O_rest": O_R, "E_rest": E_R,
                                 "n_tissue": int(inT.sum()), "p": pv}))
    return pd.concat(res, ignore_index=True)

assoc = scan(disease).merge(gene_tab, left_on="gene", right_index=True)
n_tests = len(genes) * len(tissues)
assoc["bonferroni"] = np.minimum(1, assoc.p * n_tests)
assoc.to_parquet(f"{OUT}/association.parquet")
# calibration of the scan: permute disease labels among runs of similar depth and library (mu < 3, 3-30, > 30;
# read length) and record how often any gene passes Bonferroni.
rng = np.random.default_rng(0)
strata = pd.Series(list(zip(np.digitize(coh.loc[runs, "mu"].values, [3, 30]), coh.loc[runs, "readlen"].values >= 100)))
perm_min = []
for _ in range(200):
    lab = disease.copy()
    for _, idx in strata.groupby(strata).groups.items():
        idx = np.asarray(idx); lab[idx] = rng.permutation(lab[idx])
    perm_min.append(scan(lab).p.min())
perm_min = np.array(perm_min)
assoc_stats = {"hotspot_variants": int(len(hot)), "hotspot_genes": int(len(genes)), "tests": int(n_tests),
               "pon_variants_removed": int(len(pon)), "median_run_error_rate": float(np.median(ERR)),
               "permutation_fwer": float((perm_min * n_tests < 0.05).mean()),
               "permutation_median_min_p": float(np.median(perm_min)),
               "significant": assoc[assoc.bonferroni < 0.05][["tissue", "gene", "O", "E", "n_tissue", "p", "bonferroni"]].to_dict("records")}
print("hotspot scan:", json.dumps(assoc_stats, indent=1, default=float))

# ---------------- timing / throughput ----------------
timing = pd.read_csv(f"{ROOT}/results/timing.tsv", sep="\t") if os.path.exists(f"{ROOT}/results/timing.tsv") else pd.DataFrame()
proc = {}
for f in glob.glob(f"{ROOT}/results/b*.run_info.txt"):
    b = int(re.search(r"/b(\d+)\.run_info", f).group(1)); txt = open(f).read()
    m = re.search(r'"n_processed":\s*(\d+)', txt); proc[b] = int(m.group(1)) if m else np.nan
# end-to-end elapsed time: first batch download to final BUS extraction (stage durations overlap, so
# they are not summed). Rows without epoch timestamps (batch 1 of the manuscript run was resumed and logged
# relative times starting at 0) are skipped.
st = timing[(timing.batch.astype(str) != "all") & (timing.start > 1e9)] if len(timing) else timing
end_to_end = int(st.end.max() - st.start.min()) if len(st) else None
# largest single-run batch (the deepest run): wall time and peak memory of its vk count call
deepest = None
nrun = cohort.groupby("batch").size()
single = [b for b in proc if nrun.get(b, 0) == 1 and not np.isnan(proc[b])]
if single:
    b = max(single, key=lambda b: proc[b]); txt = open(f"{ROOT}/results/b{b}.run_info.txt").read()
    w = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", txt)
    rss = re.search(r"Maximum resident set size \(kbytes\): (\d+)", txt)
    deepest = {"batch": int(b), "run_accession": cohort.loc[cohort.batch == b, "run_accession"].iloc[0],
               "reads_processed": int(proc[b]),
               "wall_s": sum(float(x) * 60 ** i for i, x in enumerate(reversed(w.group(1).split(":")))) if w else None,
               "maxrss_gb": int(rss.group(1)) / 1e6 if rss else None}
summary = {
    "runs_screened": len(runs), "read_pairs": int(cohort.loc[cohort.screened, "read_pairs"].sum()),
    "bases": int(cohort.loc[cohort.screened, "base_count"].sum()),
    "reads_processed_by_kallisto": int(np.nansum(list(proc.values()))),
    "vcrs_in_reference": int(len(t2g)), "adapter_vcrs_excluded": len(adapter),
    "calibration": calib_stats,
    "seconds": timing.groupby("stage").seconds.sum().to_dict() if len(timing) else {},
    "end_to_end_seconds": end_to_end, "deepest_run": deepest,
    "tissues_tested": tissues, "hotspot_scan": assoc_stats,
}
cohort.to_csv(f"{OUT}/samples.tsv", sep="\t", index=False)
json.dump(summary, open(f"{OUT}/summary.json", "w"), indent=1, default=float)
print(json.dumps(summary, indent=1, default=float))
