"""Annotation table for the VCRS headers of the CMC v104 GRCh38 genome reference.

As the varseek-examples sra_screens/common/build_cmc_annotation.py: joins the GRCh38 genomic HGVS table used to build the reference
(seq_id + variant -> VCRS header) with the CMC annotations (gene, protein change, CGC tier, COSMIC
sample counts, gnomAD allele frequencies).
usage: python 03_cmc_annotation.py CMC_TSV CMC_GRCH38_TSV OUT.parquet
"""
import sys
import pandas as pd

cmc_tsv, hgvs_tsv, out = sys.argv[1:4]
cols = ["GENE_NAME", "ONC_TSG", "CGC_TIER", "Mutation CDS", "Mutation AA", "Mutation Description AA", "GENOMIC_MUTATION_ID",
        "COSMIC_SAMPLE_TESTED", "COSMIC_SAMPLE_MUTATED", "DISEASE", "GNOMAD_EXOMES_AF", "GNOMAD_GENOMES_AF",
        "GNOMAD_GENOMES_NFE_AF", "CLINVAR_CLNSIG", "MUTATION_SIGNIFICANCE_TIER"]
a = pd.read_csv(cmc_tsv, sep="\t", usecols=cols, dtype=str)
s = pd.read_csv(hgvs_tsv, sep="\t", dtype=str)
s["header"] = s.seq_id + ":" + s.variant
m = s.merge(a.drop_duplicates("GENOMIC_MUTATION_ID"), on="GENOMIC_MUTATION_ID", how="left")
for c in ["GNOMAD_EXOMES_AF", "GNOMAD_GENOMES_AF", "GNOMAD_GENOMES_NFE_AF", "COSMIC_SAMPLE_MUTATED", "COSMIC_SAMPLE_TESTED"]:
    m[c] = pd.to_numeric(m[c], errors="coerce")
# whole-genome AF is the relevant population frequency for cfDNA WGS; fall back to exomes
m["gnomad_af"] = m["GNOMAD_GENOMES_AF"].fillna(m["GNOMAD_EXOMES_AF"])
m["in_gnomad"] = m[["GNOMAD_GENOMES_AF", "GNOMAD_EXOMES_AF"]].notna().any(axis=1)
m = m.drop_duplicates("header")
m.to_parquet(out)
print(m.shape, "->", out)
print("in gnomAD:", int(m.in_gnomad.sum()), "| AF>=0.01:", int((m.gnomad_af >= 0.01).sum()), "| AF>=0.95:", int((m.gnomad_af >= 0.95).sum()))
