"""COSMIC CMC TSV -> GRCh38 genomic HGVS table (GENOMIC_MUTATION_ID, seq_id, variant) for vk ref.

Same conversion as the genome COSMIC reference in ../../notebooks/Fig2_Supp7_NA12878.ipynb: the CMC has no
HGVSG column, so (seq_id, variant) are rebuilt from the GRCh38 genome position and the plus-strand
genomic alleles.

usage: python 00_cmc_to_hgvs.py CMC_TSV OUT_TSV
"""
import sys
import numpy as np
import pandas as pd

cmc_tsv, out_tsv = sys.argv[1:3]
pos_col = "Mutation genome position GRCh38"


def cmc_chunk_to_seq_id_variant(chunk):
    pos = chunk[pos_col].str.extract(r"^([^:]+):(\d+)-(\d+)$").dropna()
    chunk = chunk.loc[pos.index].copy()
    start, end = pos[1].astype("int64"), pos[2].astype("int64")
    lo, hi = np.minimum(start, end), np.maximum(start, end)  # ins/dup flanks descend on minus-strand genes

    cds = chunk["Mutation CDS"].astype(str)
    kind = np.select(
        [cds.str.contains("delins"), cds.str.contains("dup"), cds.str.contains("ins"),
         cds.str.contains("del"), cds.str.contains("inv"), cds.str.contains(">")],
        ["delins", "dup", "ins", "del", "inv", "sub"],
        default=None,
    )
    ref = chunk["GENOMIC_WT_ALLELE_SEQ"].fillna("")
    alt = chunk["GENOMIC_MUT_ALLELE_SEQ"].fillna("")
    span = np.where(lo == hi, lo.astype(str), lo.astype(str) + "_" + hi.astype(str))
    # a dup covers the duplicated bases, which sit to the left of the reported insertion point
    dup_lo, dup_hi = hi - alt.str.len(), hi - 1
    dup_span = np.where(dup_lo == dup_hi, dup_lo.astype(str), dup_lo.astype(str) + "_" + dup_hi.astype(str))

    chunk["seq_id"] = pos[0]
    chunk["variant"] = np.select(
        [kind == "sub", kind == "del", kind == "delins", kind == "ins", kind == "dup", kind == "inv"],
        ["g." + lo.astype(str) + ref + ">" + alt,
         "g." + span + "del",
         "g." + span + "delins" + alt,
         "g." + lo.astype(str) + "_" + hi.astype(str) + "ins" + alt,
         "g." + dup_span + "dup",
         "g." + span + "inv"],
        default=None,
    )
    return chunk.dropna(subset=["variant"])[["GENOMIC_MUTATION_ID", "seq_id", "variant"]]


chunks = pd.read_csv(
    cmc_tsv, sep="\t", low_memory=False, chunksize=1_000_000,
    usecols=["GENOMIC_MUTATION_ID", "Mutation CDS", "GENOMIC_WT_ALLELE_SEQ", "GENOMIC_MUT_ALLELE_SEQ", pos_col],
)
df = pd.concat([cmc_chunk_to_seq_id_variant(c) for c in chunks], ignore_index=True)
n_rows = len(df)
df = df.drop_duplicates(subset=["seq_id", "variant"])
df.to_csv(out_tsv, sep="\t", index=False)
print(f"CMC rows with a parsable GRCh38 position: {n_rows:,}; unique genomic variants: {len(df):,} -> {out_tsv}")
