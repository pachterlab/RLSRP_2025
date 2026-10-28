"""Match vk denovo records to the truth set and report recall by variant read depth.

Both sides are atomized (bcftools norm -a) so that a multi-nucleotide or delins variant that vk denovo reports as adjacent
SNVs is still matched, as in hap.py's haplotype-aware comparison. A simulated variant is detected when every one of its
atomic changes is called, and its support is the minimum alternate read count across those atoms.

Usage: python 05_match_denovo.py <work_dir> <genome.fa>
"""
import os
import subprocess
import sys

import pandas as pd

work_dir, genome_fa = sys.argv[1:3]
norm = os.path.join(work_dir, "denovo", "variants_atom.vcf.gz")
truth_atom = os.path.join(work_dir, "truth_atom.vcf.gz")
for src, dst, dedup in ((f"{work_dir}/denovo/variants.vcf.gz", norm, "-d exact"), (os.path.join(work_dir, "truth_norm.vcf.gz"), truth_atom, "")):
    # truth atoms are not deduplicated: an atom shared by two simulated variants must keep both IDs
    if not os.path.exists(dst):
        subprocess.run(f"bcftools norm -f {genome_fa} -c w -m -any -a --atom-overlaps . {src} | bcftools norm -f {genome_fa} -c w {dedup} -Oz -o {dst}", shell=True, check=True)


def read_vcf(path, info_field=None):
    cmd = f"bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%ID{chr(92)+'t%INFO/'+info_field if info_field else ''}\\n' {path}"
    out = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout
    cols = ["chrom", "pos", "ref", "alt", "id"] + ([info_field] if info_field else [])
    return pd.DataFrame([l.split("\t") for l in out.splitlines()], columns=cols)


truth = read_vcf(truth_atom)
calls = read_vcf(norm, "AO").drop(columns="id")
calls["AO"] = calls["AO"].astype(int)
calls = calls.groupby(["chrom", "pos", "ref", "alt"], as_index=False)["AO"].max()
m = truth.merge(calls, on=["chrom", "pos", "ref", "alt"], how="left")
m["AO"] = m["AO"].fillna(0).astype(int)
# min over a variant's atoms, then max over the members of a ';'-merged header
per_variant = m.groupby("id", as_index=False)["AO"].min().rename(columns={"id": "vcrs_header", "AO": "AO_denovo"})

variants = pd.read_parquet(os.path.join(work_dir, "included_variants.parquet"), columns=["vcrs_header", "number_of_reads_mutant", "vcrs_variant_type"])
variants = variants.merge(per_variant, on="vcrs_header", how="left")
variants["AO_denovo"] = variants["AO_denovo"].fillna(0).astype(int)
variants.to_parquet(os.path.join(work_dir, "denovo_matched.parquet"))

mut = variants.loc[variants["number_of_reads_mutant"] > 0]
mut = mut.assign(kind=mut["vcrs_variant_type"].eq("substitution").map({True: "substitution", False: "indel"}))
for thr in (1, 2, 3):
    tab = mut.assign(hit=mut["AO_denovo"] >= thr).groupby(["kind", "number_of_reads_mutant"])["hit"].mean().unstack(0).round(3)
    print(f"\nrecall at denovo stage, min supporting reads = {thr}\n{tab.to_string()}")
