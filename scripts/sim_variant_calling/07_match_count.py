"""Match the full varseek variant calling output (vk denovo -> vk ref -> vk count) to the truth set and report recall by
variant read depth.

Each vk denovo record is assigned the vk count read count of the VCRS that contains it (0 when vk ref filtered the record
or vk count detected no read), written to INFO/AO, and then matched with the same atomized comparison as 05_match_denovo.py.

Usage: python 07_match_count.py <work_dir> <genome.fa>
"""
import gzip
import os
import re
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd

work_dir, genome_fa = sys.argv[1:3]
adata_path = os.path.join(work_dir, "vk_count_out", "kb_count_out_vcrs", "counts_unfiltered", "adata.h5ad")
adata = ad.read_h5ad(adata_path)
counts = np.asarray(adata.X.sum(axis=0)).ravel()

# VCRS header "seq_id(GENE):g.x" (';'-merged when identical sequences) -> vk denovo "seq_id:g.x"
header_count = {}
for header, c in zip(adata.var_names, counts):
    for member in header.split(";"):
        key = re.sub(r"\([^)]*\)", "", member, count=1)
        header_count[key] = max(header_count.get(key, 0), int(c))

tsv = pd.read_csv(os.path.join(work_dir, "denovo", "variants.tsv"), sep="\t", dtype=str)
keys = (tsv["seq_id"] + ":" + tsv["variant"]).tolist()
support = [header_count.get(k, 0) for k in keys]
print(f"vk denovo records: {len(keys)}; with a VCRS in the index: {sum(k in header_count for k in keys)}; detected by vk count: {sum(s > 0 for s in support)}")

count_vcf = os.path.join(work_dir, "vk_count_calls.vcf.gz")
if not os.path.exists(count_vcf):
    raw = count_vcf.replace(".vcf.gz", ".raw.vcf")
    i = 0
    with gzip.open(os.path.join(work_dir, "denovo", "variants.vcf.gz"), "rt") as fin, open(raw, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            # vk denovo writes the TSV and VCF from the same table, so record i is TSV row i
            if support[i] > 0:
                f = line.rstrip("\n").split("\t")
                f[7] = re.sub(r"AO=\d+", f"AO={support[i]}", f[7])
                fout.write("\t".join(f) + "\n")
            i += 1
    assert i == len(keys), (i, len(keys))
    subprocess.run(f"bcftools norm -f {genome_fa} -c w -m -any -a --atom-overlaps . {raw} | bcftools norm -f {genome_fa} -c w -d exact -Oz -o {count_vcf}", shell=True, check=True)


def read_vcf(path, info_field=None):
    cmd = f"bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%ID{chr(92)+'t%INFO/'+info_field if info_field else ''}\\n' {path}"
    out = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout
    cols = ["chrom", "pos", "ref", "alt", "id"] + ([info_field] if info_field else [])
    return pd.DataFrame([l.split("\t") for l in out.splitlines()], columns=cols)


truth = read_vcf(os.path.join(work_dir, "truth_atom.vcf.gz"))
calls = read_vcf(count_vcf, "AO").drop(columns="id")
calls["AO"] = calls["AO"].astype(int)
calls = calls.groupby(["chrom", "pos", "ref", "alt"], as_index=False)["AO"].max()
m = truth.merge(calls, on=["chrom", "pos", "ref", "alt"], how="left")
m["AO"] = m["AO"].fillna(0).astype(int)
per_variant = m.groupby("id", as_index=False)["AO"].min().rename(columns={"id": "vcrs_header", "AO": "AO_count"})

variants = pd.read_parquet(os.path.join(work_dir, "denovo_matched.parquet"))
variants = variants.merge(per_variant, on="vcrs_header", how="left")
variants["AO_count"] = variants["AO_count"].fillna(0).astype(int)
variants.to_parquet(os.path.join(work_dir, "count_matched.parquet"))

mut = variants.loc[variants["number_of_reads_mutant"] > 0]
mut = mut.assign(kind=mut["vcrs_variant_type"].eq("substitution").map({True: "substitution", False: "indel"}))
for col in ("AO_denovo", "AO_count"):
    tab = mut.assign(hit=mut[col] >= 1).groupby(["kind", "number_of_reads_mutant"])["hit"].mean().unstack(0).round(3)
    print(f"\nrecall ({col} >= 1)\n{tab.to_string()}")
