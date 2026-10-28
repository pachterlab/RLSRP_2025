"""Rebuild the vk sim read parents for every variant included in the synthetic bulk RNA-seq data.

vk sim (Fig2_variant_simulation.ipynb, k=51, w=47, read_length=150) built parents with vk build at
w = read_length - (k - w) = 146, without flank optimization, repeat shortening, or merging. Reads were then
the 150-nt windows of each parent at the starting indices stored in unique_mcrs_df.

Usage: python 01_build_read_parents.py <unique_mcrs_df.parquet> <cdna.fa> <out_dir>
"""
import os
import sys

import pandas as pd
import varseek as vk

parquet, cdna, out_dir = sys.argv[1:4]
os.makedirs(out_dir, exist_ok=True)
cols = ["vcrs_header", "included_in_synthetic_reads", "list_of_read_starting_indices_wt", "list_of_read_starting_indices_mutant",
        "number_of_reads_wt", "number_of_reads_mutant", "vcrs_variant_type"]
df = pd.read_parquet(parquet, columns=cols)
df = df.loc[df["included_in_synthetic_reads"]].drop(columns="included_in_synthetic_reads")
df.to_parquet(os.path.join(out_dir, "included_variants.parquet"))

# one row per header (merged VCRS headers are ';'-joined; every member yields the same variant sequence)
variants = pd.DataFrame({"vcrs_header_sim": df["vcrs_header"], "header": df["vcrs_header"].str.split(";").str[0]})
variants["seq_ID"] = variants["header"].str.split(":").str[0]
variants["mutation_cdna"] = variants["header"].str.split(":", n=1).str[1]
variants.to_csv(os.path.join(out_dir, "variants_for_build.csv"), index=False)

read_length, k, w = 150, 51, 47
read_w = read_length - (k - w)
build = getattr(vk.build, "raw_function", None) or vk.build.__wrapped__  # vk sim called build with k > 63, which the public validator now rejects
build(sequences=cdna, variants=os.path.join(out_dir, "variants_for_build.csv"), out=os.path.join(out_dir, "vk_build"), w=read_w, k=read_w + 1,
         remove_seqs_with_wt_kmers=False, remove_alignment_to_reference=False, optimize_flanking_regions=False, shorten_repetitive_regions=False, max_ambiguous=None,
         merge_identical=False, min_seq_len=read_length, save_variants_updated_dataframe=True,
         variants_updated_csv_out=os.path.join(out_dir, "read_parents.csv"), seq_id_column="seq_ID", var_column="mutation_cdna",
         var_id_column="header", add_gene_name_to_header=False, overwrite=True, dont_create_index=True)
