"""Fig. 3 -- variant calling recovers the glioblastoma copy number signature (10x Genomics 3' v3 GBM).

Panels
------
a  figures/output/Fig3/Fig3a_chromosome_enrichment.pdf
   log2 odds ratio of malignant-specific variants per chromosome vs all tested variants; median over 20
   depth-correcting downsampling draws; colored = BH q < 0.05 in >= 80% of draws (chr7 red, chr10 blue).
b  figures/output/Fig3/Fig3b_top_genes.pdf
   genes carrying the most malignant-specific variants (variants significant in draw 0 AND in >= 10/20 draws),
   chr7 genes red.
figures/output/Fig3/Fig3_gbm_variant_cnv_signature.pdf  -- both panels side by side, as in the manuscript Fig3.pdf.

Usage (from the repo root)
--------------------------
    python figures/fig3_gbm_10x_cnv.py                 # plot from figures/source_data/gbm_10x/ (seconds)
    python figures/fig3_gbm_10x_cnv.py --recompute     # rebuild the source tables from the h5ad/tsv
                                                       # intermediates, then plot (~1 min)
    python figures/fig3_gbm_10x_cnv.py --recompute --data-dir /path/to/gbm_10x --skip-controls
    python scripts/gbm_10x_labels.py && \
    python figures/fig3_gbm_10x_cnv.py --recompute --labels-dir data/gbm_10x_labels_rebuild
                                                       # full chain from the kb count matrix (~2 min)

Tables in figures/source_data/gbm_10x/ (tracked; written by --recompute)
-----------------------------------------------------------------------
chromosome_enrichment.tsv        panel a: per chromosome n_draws_sig / frac_sig / median OR (all draws) /
                                 median OR (significant draws only) / log2_or / sig (>= 80% of draws)
malignant_specific_variants.tsv  the 822 malignant-specific VCRSs of draw 0 (seed 0) with rates, enrichment,
                                 p/q, substitution class, gene, chromosome, n_draws_sig (out of 20) and
                                 `stable` (n_draws_sig >= 10). Panel b = stable rows.
controls.tsv                     negative controls: 10 label permutations and myeloid vs oligodendrocyte
control_myeloid_vs_oligo_chromosomes.tsv   per-chromosome ORs for the myeloid-vs-oligo contrast (chr6 OR)
summary_numbers.tsv              every number quoted in the Results paragraph, recomputed
malignancy_reference.tsv         per-cell labels (malignant (hi-conf) / normal (hi-conf) / ambiguous); input,
                                 copied from the analysis directory (produced by scripts/gbm_10x_labels.py, see below)

Inputs for --recompute (default --data-dir data/gbm_10x, falling back to
/home/jrich/Desktop/varseek-examples/data/gbm_10x where they were produced)
------------------------------------------------------------------------
gex_annotated.h5ad               kb count gene expression after QC (5,258 cells), with marker-score Leiden
                                 compartments and infercnvpy calls (`compartment`, `layers['counts']`)
malignancy_reference.tsv         three-way per-cell label (1,378 malignant hi-conf / 1,477 normal hi-conf /
                                 2,403 ambiguous)
vk_count_out/adata_cleaned.h5ad  vk count VCRS matrix, 5,604 cells x 232,041 VCRSs
variants/variants.tsv            vk denovo calls (523,105), only for the substitution-spectrum numbers
kb_standard_out/counts_unfiltered/adata.h5ad + whitelist_cells.txt   only for the 5,604-cell number

Dataset: 10x Genomics "Human Glioblastoma Multiforme: 3' v3 Whole Transcriptome Analysis" (Cell Ranger 4.0.0),
https://www.10xgenomics.com/datasets/human-glioblastoma-multiforme-3-v-3-whole-transcriptome-analysis-3-standard-4-0-0
FASTQs:  https://cf.10xgenomics.com/samples/cell-exp/4.0.0/Parent_SC3v3_Human_Glioblastoma/Parent_SC3v3_Human_Glioblastoma_fastqs.tar (19 GB; 2 lanes, 250.7M reads, 91 bp R2)
Cell Ranger filtered matrix (on-list of 5,604 barcodes): .../Parent_SC3v3_Human_Glioblastoma_filtered_feature_bc_matrix.h5
Reference: Ensembl GRCh38 release 114 (primary-assembly DNA + GTF, `gget ref -w dna,gtf -r 114 human`).

Upstream long-running steps (documented, NOT re-run here; see scripts/gbm_10x_pipeline.py, which is the
GBM-only port of varseek-examples/trash/celltype_pipeline.py and notebooks/Fig2_gbm_denovo.ipynb; varseek 0.2.0,
env varseek_fresh, 32 threads, run on 2026-08-11, logs in varseek-examples/logs/{gbm_standard,gbm_denovo,
gbm_ref,gbm_count}.log)
    python scripts/gbm_10x_pipeline.py download   # FASTQ tar + filtered matrix; on-list = Cell Ranger barcodes
    python scripts/gbm_10x_pipeline.py standard   # kb ref (standard, GRCh38 r114) + kb count -x 10XV3 -w on-list
                                                  #   (68.8% pseudoaligned; ~8 min)
    python scripts/gbm_10x_pipeline.py denovo     # vk denovo: STAR 2.7.10b on R2, min_vaf 0.05, min_counts 5,
                                                  #   min_mapq/baseq 20, disable_baq -> 523,105 calls (~32 min)
    python scripts/gbm_10x_pipeline.py ref        # vk ref w=40 k=41 species=human (~7 min) -> vcrs index
    python scripts/gbm_10x_pipeline.py count      # vk count -x 10XV3 -k 41 --strand unstranded min_counts=1,
                                                  #   -w on-list -> vk_count_out/adata_cleaned.h5ad (~7 min)
    python scripts/gbm_10x_labels.py              # expression QC, marker scores over Leiden, infercnvpy ->
                                                  #   gex_annotated.h5ad + malignancy_reference.tsv (minutes;
                                                  #   reconstructed; reproduces both files exactly, ~40 s)

Analysis provenance: plotting and the 20-draw aggregation are ported from
varseek-examples/trash/plot_gbm_figure.py (which produced the manuscript Fig3.pdf byte-for-byte, 35,646 B,
2026-10-04); the depth-corrected contrast and controls from varseek-examples/trash/gbm_controls.py; the
substitution spectrum from varseek-examples/trash/celltype_analysis.py. The original single-draw table
vcrs_malignant_depthcorrected.tsv (822 rows) was written by unsaved session code; `contrast()` with seed 0
reproduces it exactly (same 822 VCRSs, rates, p and q values), so it is regenerated here from draw 0. The label
code was also unsaved; scripts/gbm_10x_labels.py is a reconstruction that reproduces gex_annotated.h5ad's scores,
clusters, CNV calls and malignancy_reference.tsv exactly.
"""
import argparse
import os
import shutil
import sys

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.stats import fisher_exact  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import DATA_DIR, SOURCE_DATA_DIR, out_dir_for  # noqa: E402

FIGURE = "Fig3"
SRC = os.path.join(SOURCE_DATA_DIR, "gbm_10x")
DEFAULT_DATA_DIRS = [os.path.join(DATA_DIR, "gbm_10x"), "/home/jrich/Desktop/varseek-examples/data/gbm_10x"]

# ---- analysis parameters (Methods, "Statistical analysis") ----
N_DRAWS = 20        # independent downsampling draws, seeds 0..19
MIN_FRAC = 0.8      # chromosome called if q < 0.05 in >= 80% of draws
N_PERM = 10         # label permutations (seeds 100..109)
MIN_CELLS = 25      # background = VCRSs detected in >= 25 cells after downsampling
ENRICH = 5.0        # candidate VCRSs: (rate_a + 1e-3) / (rate_b + 1e-3) >= 5
EPS = 1e-3
ORDER = [str(i) for i in range(1, 23)] + ["X"]

# ---- palette / style (verbatim from plot_gbm_figure.py) ----
SURFACE = "#fcfcfb"
INK = INK2 = MUTED = "#0b0b0b"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
WARM = "#e34948"   # enriched / gained
COOL = "#2a78d6"   # depleted / lost
FLAT = "#d8d7d0"   # did not pass
RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial", "mathtext.bf": "Arial:bold",
    "mathtext.cal": "Arial", "mathtext.sf": "Arial", "mathtext.tt": "Arial", "mathtext.default": "regular",
}


# =====================================================================================================
# analysis (ported from gbm_controls.py / plot_gbm_figure.py / celltype_analysis.py)
# =====================================================================================================
def chrom_of(ix):
    return pd.Series(ix, index=ix).str.extract(r"^([^(:]+)")[0]


def gene_of(ix):
    return pd.Series(ix, index=ix).str.extract(r"\(([^)]*)\)")[0]


def classify_variants(ids):
    """Substitution class per VCRS/variant id: editing-like (A>G/T>C), other SNV, indel."""
    s = pd.Series(list(ids), index=list(ids), dtype="object")
    sub = s.str.extract(r"([ACGT])>([ACGT])")
    out = pd.DataFrame(index=s.index)
    out["is_snv"] = sub[0].notna()
    out["substitution"] = np.where(out["is_snv"], sub[0].astype(str) + ">" + sub[1].astype(str), None)
    out["is_indel"] = s.str.contains("del|ins", regex=True, na=False)
    edit = out["substitution"].isin(["A>G", "T>C"])
    out["klass"] = np.where(edit, "editing-like (A>G/T>C)",
                            np.where(out["is_snv"], "other SNV", np.where(out["is_indel"], "indel", "other")))
    return out


def substitution_spectrum(ids):
    c = classify_variants(ids)
    spec = c.loc[c["is_snv"], "substitution"].value_counts()
    ti = {"A>G", "G>A", "C>T", "T>C"}
    titv = spec[spec.index.isin(ti)].sum() / max(spec[~spec.index.isin(ti)].sum(), 1)
    frac_edit = spec.reindex(["A>G", "T>C"]).fillna(0).sum() / max(spec.sum(), 1)
    return spec, {"ti_tv": float(titv), "editing_fraction": float(frac_edit), "n_snv": int(spec.sum()),
                  "n_total": int(len(c))}


def downsample_rows(X, target, rng):
    """Multivariate-hypergeometric downsampling of each cell's variant counts to `target` total."""
    import scipy.sparse as sp
    Xc = X.tocsr().copy()
    out = np.zeros_like(Xc.data)
    for i in range(Xc.shape[0]):
        s, e = Xc.indptr[i], Xc.indptr[i + 1]
        row = np.rint(Xc.data[s:e]).astype(np.int64)
        tot = row.sum()
        out[s:e] = row if (tot <= target or tot == 0) else rng.multivariate_hypergeometric(row, target)
    Xd = sp.csr_matrix((out, Xc.indices, Xc.indptr), shape=Xc.shape)
    Xd.eliminate_zeros()
    return Xd


def contrast(X, group_a, group_b, var_names, rng, label):
    """One depth-corrected two-group contrast (gbm_controls.contrast, level='chrom').

    Downsample every cell to the 10th percentile of total variant UMIs among the two groups, drop cells below
    it, keep VCRSs detected in >= MIN_CELLS cells, test those with >= ENRICH-fold detection-rate enrichment in
    group a by one-sided Fisher (BH q < 0.05), then test each chromosome's share of the significant VCRSs
    against its share of the background (two-sided Fisher, BH over 23 chromosomes).
    """
    vtot = np.asarray(X.sum(1)).ravel()
    both = group_a | group_b
    target = int(np.percentile(vtot[both], 10))
    Xd = downsample_rows(X, target, rng)
    enough = np.asarray(Xd.sum(1)).ravel() >= target
    a, b = group_a & enough, group_b & enough
    if a.sum() < 30 or b.sum() < 30:
        return None
    D = (Xd > 0).astype(np.float32)
    ra = np.asarray(D[a].mean(axis=0)).ravel()
    rb = np.asarray(D[b].mean(axis=0)).ravel()
    ncell = np.asarray(D.sum(axis=0)).ravel()
    keep = ncell >= MIN_CELLS
    enr = (ra + EPS) / (rb + EPS)
    idx = np.where(keep & (enr >= ENRICH))[0]
    na, nb = int(a.sum()), int(b.sum())
    res = {"label": label, "target": target, "n_a": na, "n_b": nb, "n_tested": int(keep.sum()),
           "n_candidates": int(len(idx)), "n_sig": 0, "chrom_hits": {}, "chrom_or": {}, "sig_ids": [],
           "sig_table": None, "chrom_table": None}
    if not len(idx):
        return res
    pv = []
    for j in idx:
        ka = int(round(ra[j] * na)); kb = int(round(rb[j] * nb))
        pv.append(fisher_exact([[ka, na - ka], [kb, nb - kb]], alternative="greater")[1])
    q = multipletests(pv, method="fdr_bh")[1]
    pv = np.asarray(pv)
    sel = q < 0.05
    sig_ids = pd.Index(var_names[idx][sel])
    res["sig_table"] = pd.DataFrame({"rate_malignant": ra[idx][sel], "rate_normal": rb[idx][sel],
                                     "n_cells": ncell[idx][sel], "enrichment": enr[idx][sel],
                                     "pvalue": pv[sel], "qvalue": q[sel]}, index=sig_ids)
    tab = pd.DataFrame({"significant": chrom_of(sig_ids).value_counts(),
                        "background": chrom_of(pd.Index(var_names[keep])).value_counts()}).reindex(ORDER).fillna(0)
    ts, tb = tab["significant"].sum(), tab["background"].sum()
    if ts > 0:
        rows = []
        for c in tab.index:
            ka = int(tab.loc[c, "significant"]); kb = int(ts - ka)
            da = int(tab.loc[c, "background"]); db = int(tb - da)
            orr, p = fisher_exact([[ka, kb], [da, db]])
            rows.append({"chrom": c, "n_significant": ka, "n_background": da, "odds_ratio": orr, "pvalue": p})
        cs = pd.DataFrame(rows).set_index("chrom")
        cs["qvalue"] = multipletests(cs["pvalue"], method="fdr_bh")[1]
        res["chrom_table"] = cs
        res["chrom_hits"] = {c: (round(cs.loc[c, "odds_ratio"], 2), float(cs.loc[c, "qvalue"]))
                             for c in cs.index[cs["qvalue"] < 0.05]}
        res["chrom_or"] = {c: float(cs.loc[c, "odds_ratio"]) for c in cs.index}
    res["n_sig"] = int(len(sig_ids))
    res["sig_ids"] = list(sig_ids)
    return res


def resolve_data_dir(data_dir):
    cands = [data_dir] if data_dir else DEFAULT_DATA_DIRS
    for d in cands:
        if os.path.isfile(os.path.join(d, "vk_count_out", "adata_cleaned.h5ad")):
            return d
    sys.exit(f"could not find vk_count_out/adata_cleaned.h5ad under any of {cands}")


def load(base, labels_dir=None):
    labels_dir = labels_dir or base
    import scanpy as sc
    import scipy.sparse as sp
    gex = sc.read_h5ad(f"{labels_dir}/gex_annotated.h5ad")
    vc = sc.read_h5ad(f"{base}/vk_count_out/adata_cleaned.h5ad")
    vc_all = vc
    cells = gex.obs_names.intersection(vc.obs_names)
    gex, vc = gex[cells].copy(), vc[cells].copy()
    ref = pd.read_csv(f"{labels_dir}/malignancy_reference.tsv", sep="\t", index_col=0)["reference"].reindex(cells)
    X = (vc.X.tocsr() if sp.issparse(vc.X) else sp.csr_matrix(vc.X)).astype(np.float64)
    return gex, vc_all, ref, X, np.asarray(vc.var_names)


def recompute(base, skip_controls=False, labels_dir=None):
    labels_dir = labels_dir or base
    os.makedirs(SRC, exist_ok=True)
    print(f"[recompute] reading intermediates from {base}")
    gex, vc_all, ref, X, var_names = load(base, labels_dir)
    print(f"[recompute] labels (gex_annotated.h5ad, malignancy_reference.tsv) from {labels_dir}")
    hm = (ref == "malignant (hi-conf)").values
    hn = (ref == "normal (hi-conf)").values
    numbers = []

    def note(key, value, manuscript):
        numbers.append({"quantity": key, "recomputed": value, "manuscript": manuscript})
        print(f"  {key:60s} {value!s:>14}   (manuscript: {manuscript})")

    # ---------- the 20 downsampling draws ----------
    hits, all_or, sig_counts, draws = {}, {}, {}, []
    draw0 = None
    for d in range(N_DRAWS):
        r = contrast(X, hm, hn, var_names, np.random.default_rng(d), f"draw{d}")
        draws.append(r)
        if d == 0:
            draw0 = r
        for c, (orr, q) in r["chrom_hits"].items():
            hits.setdefault(c, []).append(orr)
        for c, orr in r["chrom_or"].items():
            all_or.setdefault(c, []).append(orr)
        for v in r["sig_ids"]:
            sig_counts[v] = sig_counts.get(v, 0) + 1
        print(f"  draw {d:2d}: target {r['target']} UMI, {r['n_a']} vs {r['n_b']} cells, {r['n_sig']} sig, "
              f"chromosomes q<0.05: {r['chrom_hits']}")

    st = pd.DataFrame(index=ORDER)
    st["n_draws_sig"] = [len(hits.get(c, [])) for c in ORDER]
    st["frac_sig"] = st["n_draws_sig"] / N_DRAWS
    st["odds_ratio"] = [np.median(all_or[c]) if c in all_or else np.nan for c in ORDER]
    st["odds_ratio_when_sig"] = [np.median(hits[c]) if c in hits else np.nan for c in ORDER]
    st["log2_or"] = np.log2(st["odds_ratio"])
    st["sig"] = st["frac_sig"] >= MIN_FRAC
    st.index.name = "chrom"
    st.to_csv(os.path.join(SRC, "chromosome_enrichment.tsv"), sep="\t")

    sig = draw0["sig_table"].copy()
    sig.index.name = "variant"
    sig["klass"] = classify_variants(sig.index)["klass"].values
    sig["gene"] = gene_of(sig.index).values
    sig["chrom"] = chrom_of(sig.index).values
    sig["n_draws_sig"] = [sig_counts.get(v, 0) for v in sig.index]
    sig["stable"] = sig["n_draws_sig"] >= N_DRAWS / 2
    sig = sig.sort_values("pvalue", kind="mergesort")
    sig.to_csv(os.path.join(SRC, "malignant_specific_variants.tsv"), sep="\t")
    shutil.copy2(os.path.join(labels_dir, "malignancy_reference.tsv"), os.path.join(SRC, "malignancy_reference.tsv"))

    # ---------- numbers quoted in the Results ----------
    print("[recompute] Results numbers")
    var_tsv = os.path.join(base, "variants", "variants.tsv")
    if os.path.isfile(var_tsv):
        v = pd.read_csv(var_tsv, sep="\t", dtype=str)
        ids = (v["seq_id"] + ":" + v["variant"]).tolist()
        spec, s = substitution_spectrum(ids)
        note("vk denovo candidates", len(ids), "523,105")
        note("A>G + T>C share of SNV calls (%)", round(100 * s["editing_fraction"], 1), "55.5")
        note("Ti/Tv of SNV calls", round(s["ti_tv"], 2), "3.12")
    note("VCRSs detected (vk count matrix columns)", vc_all.n_vars, "232,041")
    import scipy.sparse as sp
    Xa = vc_all.X if sp.issparse(vc_all.X) else sp.csr_matrix(vc_all.X)
    note("median VCRSs detected per cell (all cells)", int(np.median(np.asarray((Xa > 0).sum(1)).ravel())), "427")
    note("cells in vk count matrix (Cell Ranger on-list)", vc_all.n_obs, "5,604")
    note("cells passing expression QC", int(gex.n_obs), "5,258")
    if {"marker_malignant", "cnv_malignant"} <= set(gex.obs.columns):
        agree = float((gex.obs["marker_malignant"] == gex.obs["cnv_malignant"]).mean())
        note("marker / inferred-CNV label agreement (%)", round(100 * agree, 1), "70.6")
    note("high-confidence malignant cells", int(hm.sum()), "1,378")
    note("high-confidence non-malignant cells", int(hn.sum()), "1,477")
    umi = np.asarray(gex.layers["counts"].sum(1)).ravel()
    note("median UMIs, malignant hi-conf", float(np.median(umi[hm])), "15,950")
    note("median UMIs, non-malignant hi-conf", float(np.median(umi[hn])), "5,388")
    note("malignant-specific VCRSs (draw 0, BH q<0.05)", len(sig), "822")
    kc = sig["klass"].value_counts()
    note("  other SNV / editing-like / indel", f"{kc.get('other SNV', 0)}/{kc.get('editing-like (A>G/T>C)', 0)}/"
         f"{kc.get('indel', 0)}", "473/181/168")
    for c, ms in [("7", "OR 1.92, 20/20"), ("10", "OR 0.37, 17/20"), ("6", "OR 0.58, 14/20"), ("15", "10/20")]:
        note(f"chr{c}: median OR all draws | median OR sig draws | n draws sig",
             f"{st.loc[c, 'odds_ratio']:.3f}|{st.loc[c, 'odds_ratio_when_sig']:.3f}|{st.loc[c, 'n_draws_sig']}", ms)
    others = st.drop(["6", "7", "10", "15"])["frac_sig"].max()
    note("max frac of draws significant, other chromosomes", others, "<= 0.05")
    g_all = sig["gene"].value_counts()
    note("top genes, all 822", ", ".join(f"{g} {n}" for g, n in g_all.head(7).items()),
         "SEC61G 10, PCDH9 7, PTN/EGFR/LANCL2/IGFBP5/TNC 6")
    g_st = sig.loc[sig["stable"], "gene"].value_counts()
    note("top genes, stable (panel b)", ", ".join(f"{g} {n}" for g, n in g_st.head(7).items()), "(Fig. 3b)")

    # ---------- negative controls ----------
    if not skip_controls:
        print("[recompute] negative controls")
        ctrl = []
        idx_both = np.where(hm | hn)[0]
        n_a = int(hm.sum())
        for r in range(N_PERM):
            pr = np.random.default_rng(100 + r)
            sh = pr.permutation(idx_both)
            ga = np.zeros(len(ref), bool); ga[sh[:n_a]] = True
            gb = np.zeros(len(ref), bool); gb[sh[n_a:]] = True
            res = contrast(X, ga, gb, var_names, pr, f"permutation_{r}")
            ctrl.append({"control": res["label"], "n_a": res["n_a"], "n_b": res["n_b"], "n_sig": res["n_sig"],
                         "n_chrom_q05": len(res["chrom_hits"]), "chrom_hits": str(res["chrom_hits"])})
            print(f"  {ctrl[-1]}")
        comp = gex.obs["compartment"].astype(str).values
        nonmal = ~hm
        ga, gb = (comp == "myeloid") & nonmal, (comp == "oligo") & nonmal
        res = contrast(X, ga, gb, var_names, np.random.default_rng(7), "myeloid_vs_oligodendrocyte")
        ctrl.append({"control": res["label"], "n_a": res["n_a"], "n_b": res["n_b"], "n_sig": res["n_sig"],
                     "n_chrom_q05": len(res["chrom_hits"]), "chrom_hits": str(res["chrom_hits"])})
        print(f"  {ctrl[-1]}")
        pd.DataFrame(ctrl).to_csv(os.path.join(SRC, "controls.tsv"), sep="\t", index=False)
        if res["chrom_table"] is not None:
            res["chrom_table"].to_csv(os.path.join(SRC, "control_myeloid_vs_oligo_chromosomes.tsv"), sep="\t")
            note("myeloid vs oligodendrocyte chr6 OR", round(res["chrom_or"].get("6", np.nan), 2), "2.75")
        perm = pd.DataFrame(ctrl[:-1])
        note("permutations: max sig VCRSs | max chromosomes q<0.05",
             f"{perm['n_sig'].max()}|{perm['n_chrom_q05'].max()}", "negative (none)")

    pd.DataFrame(numbers).to_csv(os.path.join(SRC, "summary_numbers.tsv"), sep="\t", index=False)
    print(f"[recompute] wrote tables to {SRC}")


# =====================================================================================================
# plotting (verbatim layout from plot_gbm_figure.make_figure)
# =====================================================================================================
def draw_panel_a(axA, st, letter=True):
    vals = st["log2_or"].fillna(0).values
    colors = [WARM if (s and v > 0) else COOL if (s and v < 0) else FLAT for s, v in zip(st["sig"], vals)]
    x = np.arange(len(st))
    axA.bar(x, vals, width=0.68, color=colors, linewidth=0)
    axA.axhline(0, color=AXIS, lw=1, zorder=1)
    axA.set_xticks(x)
    axA.set_xticklabels(st.index, fontsize=7.5)
    axA.set_ylabel("malignant-specific variants\nlog$_2$ odds ratio vs all tested", fontsize=9)
    axA.set_xlabel("chromosome", fontsize=9)
    axA.yaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    axA.set_axisbelow(True)
    axA.tick_params(length=0)
    for c in st.index[st["sig"]]:
        i = list(st.index).index(c)
        v = vals[i]
        up = v > 0
        axA.annotate(f"chr{c}\nOR {st.loc[c, 'odds_ratio']:.2f}", xy=(i, v + (0.07 if up else -0.07)), ha="center",
                     va="bottom" if up else "top", fontsize=7.4, color=WARM if up else COOL, linespacing=1.3,
                     fontweight="bold")
    pad = 0.75
    axA.set_ylim(min(vals.min() - pad, -pad), max(vals.max() + pad, pad))
    if letter:
        axA.text(-0.135, 1.04, "a", transform=axA.transAxes, fontsize=15, va="bottom", ha="left", color=INK)


def draw_panel_b(axB, sig, letter=True):
    gdf = pd.DataFrame({"gene": gene_of(sig.index).values, "chrom": chrom_of(sig.index).values}).dropna(subset=["gene"])
    # same row order as the original: groupby(gene, chrom) sorts alphabetically, then a stable-for-ties quicksort
    top = (gdf.groupby(["gene", "chrom"]).size().reset_index(name="n")
           .sort_values("n", ascending=False).head(12).iloc[::-1])
    y = np.arange(len(top))
    axB.barh(y, top["n"], height=0.66, color=[WARM if c == "7" else FLAT for c in top["chrom"]], linewidth=0)
    axB.set_yticks(y)
    axB.set_yticklabels(top["gene"], fontsize=8.5)
    for i, (n, c) in enumerate(zip(top["n"], top["chrom"])):
        axB.text(n + 0.12, i, f"{int(n)}", va="center", fontsize=8, color=INK2,
                 fontweight="bold" if c == "7" else "normal")
    axB.set_xlabel("malignant-specific variants in gene", fontsize=9)
    axB.xaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    axB.set_axisbelow(True)
    axB.tick_params(length=0)
    axB.set_xlim(0, top["n"].max() * 1.18)
    if letter:
        axB.text(-0.235, 1.04, "b", transform=axB.transAxes, fontsize=15, va="bottom", ha="left", color=INK)
    axB.legend(handles=[Patch(facecolor=WARM, label="chr7 (gained)"), Patch(facecolor=FLAT, label="other chromosome")],
               loc="lower right", frameon=False, fontsize=8, labelcolor=INK2, handlelength=1.1, handleheight=1.1,
               borderpad=0.2)


def plot():
    st = pd.read_csv(os.path.join(SRC, "chromosome_enrichment.tsv"), sep="\t", dtype={"chrom": str}).set_index("chrom")
    st["sig"] = st["sig"].astype(str).str.lower() == "true"
    sig = pd.read_csv(os.path.join(SRC, "malignant_specific_variants.tsv"), sep="\t", index_col=0)
    stable = sig[sig["stable"].astype(str).str.lower() == "true"]
    out = out_dir_for(FIGURE)
    with mpl.rc_context(RC):
        fig, (axA, axB) = plt.subplots(1, 2, figsize=(11.6, 4.6), dpi=150,
                                       gridspec_kw={"width_ratios": [1.55, 1.0], "wspace": 0.32})
        draw_panel_a(axA, st)
        draw_panel_b(axB, stable)
        p = os.path.join(out, "Fig3_gbm_variant_cnv_signature.pdf")
        fig.savefig(p, bbox_inches="tight")
        fig.savefig(p.replace(".pdf", ".png"), bbox_inches="tight", dpi=300)
        plt.close(fig)
        print(f"wrote {p}")
        for name, fn, w, data in [("Fig3a_chromosome_enrichment.pdf", draw_panel_a, 11.6 * 1.55 / 2.87, st),
                                  ("Fig3b_top_genes.pdf", draw_panel_b, 11.6 * 1.0 / 2.87, stable)]:
            fig, ax = plt.subplots(figsize=(w, 4.6))
            fn(ax, data)
            fig.savefig(os.path.join(out, name), bbox_inches="tight")
            plt.close(fig)
            print(f"wrote {os.path.join(out, name)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--recompute", action="store_true", help="rebuild figures/source_data/gbm_10x/ from intermediates")
    ap.add_argument("--data-dir", default=None, help="directory with gex_annotated.h5ad, malignancy_reference.tsv, "
                    "vk_count_out/adata_cleaned.h5ad (default data/gbm_10x, then varseek-examples/data/gbm_10x)")
    ap.add_argument("--labels-dir", default=None, help="directory with gex_annotated.h5ad + malignancy_reference.tsv "
                    "(default: --data-dir; e.g. data/gbm_10x_labels_rebuild written by scripts/gbm_10x_labels.py)")
    ap.add_argument("--skip-controls", action="store_true", help="with --recompute: skip the 11 control contrasts")
    a = ap.parse_args()
    if a.recompute:
        recompute(resolve_data_dir(a.data_dir), skip_controls=a.skip_controls, labels_dir=a.labels_dir)
    plot()


if __name__ == "__main__":
    main()
