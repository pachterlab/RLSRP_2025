"""FinaleDB cohort: every FinaleDB sequencing run whose raw reads are publicly downloadable.

FinaleDB (Zheng et al. 2021) holds 2,579 paired-end cfDNA WGS runs but stores only fragment
coordinates. The raw reads live in the source repositories: Cristiano 2019, Jiang 2015 and Sun 2019
in EGA (no SRA accession), and Adalsteinsson 2017 (phs001417), Burnham 2018 (phs001564) and
Rabinowitz 2019 (phs001650) in dbGaP-controlled SRA. Each SRA accession's access status is queried
from the NCBI SDL locate service; the runs that resolve without authorization (Snyder et al. 2016,
GEO GSE71378) form the cohort.

Batches are filled greedily (largest runs first) up to MAX_PAIRS read pairs, and large and small
batches are interleaved so that the uncompressed FASTQs of two consecutive batches (one being
genotyped, the next being converted) fit on disk together.

usage: python 01_cohort.py ROOT       -> ROOT/finaledb_seqruns.json, ROOT/access.tsv, ROOT/cohort.tsv
"""
import json, os, sys, time, urllib.request
import pandas as pd

ROOT = sys.argv[1]
MAX_PAIRS = float(os.environ.get("MAX_PAIRS", 6e8))
os.makedirs(ROOT, exist_ok=True)

meta_json = f"{ROOT}/finaledb_seqruns.json"
if not os.path.exists(meta_json):
    with urllib.request.urlopen("https://finaledb.research.cchmc.org/api/v1/seqrun?limit=5000", timeout=300) as r:
        open(meta_json, "wb").write(r.read())
runs = json.load(open(meta_json))["results"]

rows = []
for r in runs:
    smp = r.get("sample") or {}
    rows.append({"finaledb_id": f"EE{r['id']}", "sra": (r.get("altId") or {}).get("SRA"),
                 "study": r["publication"]["citeShort"], "sample": smp.get("name"),
                 "tissue": smp.get("tissue"), "disease": smp.get("disease"),
                 "frag_hg38": r["fragNum"].get("hg38"), "readlen": r["seqConfig"].get("readlen")})
fdb = pd.DataFrame(rows)
print(f"FinaleDB runs: {len(fdb):,}; with an SRA accession: {fdb.sra.notna().sum():,}")

access_tsv = f"{ROOT}/access.tsv"
done = pd.read_csv(access_tsv, sep="\t") if os.path.exists(access_tsv) else pd.DataFrame(columns=["sra", "status", "msg"])
todo = [s for s in fdb.sra.dropna() if s not in set(done.sra)]
new = []
for s in todo:
    for attempt in range(3):
        try:
            with urllib.request.urlopen(f"https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc={s}", timeout=60) as r:
                res = json.load(r)["result"][0]
            new.append({"sra": s, "status": int(res.get("status", 0)), "msg": res.get("msg", "")})
            break
        except Exception as e:  # transient network errors
            time.sleep(3)
access = pd.concat([done, pd.DataFrame(new)], ignore_index=True)
access.to_csv(access_tsv, sep="\t", index=False)

fdb = fdb.merge(access, on="sra", how="left")
fdb["access"] = "no SRA accession (EGA)"
fdb.loc[fdb.status == 200, "access"] = "public SRA"
fdb.loc[fdb.status == 403, "access"] = "controlled (dbGaP)"
fdb.to_csv(f"{ROOT}/finaledb_runs_access.tsv", sep="\t", index=False)
print(fdb.groupby(["study", "access"]).size().to_string())

c = fdb[fdb.access == "public SRA"].copy()
ena = []
for s in c.sra:
    url = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={s}&result=read_run"
           "&fields=run_accession,sample_title,read_count,base_count,fastq_bytes")
    with urllib.request.urlopen(url, timeout=120) as r:
        ena.append(pd.read_csv(r, sep="\t").iloc[0])
ena = pd.DataFrame(ena).rename(columns={"run_accession": "sra", "read_count": "read_pairs"})
c = c.merge(ena[["sra", "sample_title", "read_pairs", "base_count"]], on="sra")
c["group"] = c.disease.map(lambda d: "Healthy" if d == "Healthy" else ("Cancer" if isinstance(d, str) and "cancer" in d.lower() else "Non-cancer disease"))

# batches: first-fit decreasing on read pairs, then interleave large and small batches
c = c.sort_values("read_pairs", ascending=False).reset_index(drop=True)
bins = []
for i, n in enumerate(c.read_pairs):
    for b in bins:
        if b["pairs"] + n <= MAX_PAIRS:
            b["idx"].append(i); b["pairs"] += n; break
    else:
        bins.append({"idx": [i], "pairs": n})
bins.sort(key=lambda b: -b["pairs"])
order = []
lo, hi = 0, len(bins) - 1
while lo <= hi:
    order.append(bins[lo]); lo += 1
    if lo <= hi:
        order.append(bins[hi]); hi -= 1
c["batch"] = -1
for bi, b in enumerate(order):
    c.loc[b["idx"], "batch"] = bi
c = c.sort_values(["batch", "read_pairs"], ascending=[True, False]).rename(columns={"sra": "run_accession"})
c.to_csv(f"{ROOT}/cohort.tsv", sep="\t", index=False)
print(f"cohort: {len(c)} runs, {c.read_pairs.sum() / 1e9:.2f} B read pairs, {c.base_count.sum() / 1e12:.2f} Tb, {c.batch.nunique()} batches")
print(c.groupby("batch").agg(runs=("run_accession", "size"), pairs=("read_pairs", "sum")).to_string())
