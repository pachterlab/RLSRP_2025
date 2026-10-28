"""Score varseek variant calling against the full COSMIC CMC catalog, as the comparator tools were scored in
unique_mcrs_df.parquet: a catalog variant is detected when every one of its atomic changes is matched by a vk count call
(vk_count_calls.vcf.gz from 07_match_count.py, atomized, INFO/AO = vk count reads), AD_ALT is the minimum AO across its
atoms, TP = detected and simulated with variant reads, FP = detected and not simulated with variant reads.

Usage: python 10_catalog_match.py <work_dir> <catalog_norm.vcf.gz> <unique_mcrs_df.parquet> <genome.fa> <out.parquet>
"""
import os
import subprocess
import sys

import pandas as pd

work_dir, catalog_norm, unique_parquet, genome_fa, out_parquet = sys.argv[1:6]
catalog_atom = catalog_norm.replace("_norm.vcf.gz", "_atom.vcf.gz")
if not os.path.exists(catalog_atom):
    # not deduplicated: an atom shared by two catalog variants must keep both IDs
    subprocess.run(f"bcftools norm -f {genome_fa} -c w -m -any -a --atom-overlaps . {catalog_norm} | bcftools norm -f {genome_fa} -c w -Oz -o {catalog_atom}", shell=True, check=True)


def read_vcf(path, info_field=None):
    cmd = f"bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%ID{chr(92)+'t%INFO/'+info_field if info_field else ''}\\n' {path}"
    out = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout
    cols = ["chrom", "pos", "ref", "alt", "id"] + ([info_field] if info_field else [])
    return pd.DataFrame([l.split("\t") for l in out.splitlines()], columns=cols)


catalog = read_vcf(catalog_atom)
calls = read_vcf(os.path.join(work_dir, "vk_count_calls.vcf.gz"), "AO").drop(columns="id")
calls["AO"] = calls["AO"].astype(int)
calls = calls.groupby(["chrom", "pos", "ref", "alt"], as_index=False)["AO"].max()
m = catalog.merge(calls, on=["chrom", "pos", "ref", "alt"], how="left")
m["AO"] = m["AO"].fillna(0).astype(int)
per_variant = m.groupby("id", as_index=False)["AO"].min().rename(columns={"id": "vcrs_header", "AO": "AD_ALT_varseek_variant_calling"})

df = pd.read_parquet(unique_parquet, columns=["vcrs_header", "vcrs_variant_type", "number_of_reads_mutant", "included_in_synthetic_reads_mutant"])
df = df.merge(per_variant, on="vcrs_header", how="left")
df["AD_ALT_varseek_variant_calling"] = df["AD_ALT_varseek_variant_calling"].fillna(0).astype(int)
detected = df["AD_ALT_varseek_variant_calling"] >= 1
truth = df["number_of_reads_mutant"] > 0
df["TP_varseek_variant_calling"] = detected & truth
df["FP_varseek_variant_calling"] = detected & ~truth
df["FN_varseek_variant_calling"] = ~detected & truth
df.loc[~detected, "AD_ALT_varseek_variant_calling"] = pd.NA
df.to_parquet(out_parquet)
tp, fp = df["TP_varseek_variant_calling"].sum(), df["FP_varseek_variant_calling"].sum()
print(f"catalog variants: {len(df)}; detected: {int(detected.sum())}; TP {tp}, FP {fp}, precision {tp / (tp + fp):.4f}")
