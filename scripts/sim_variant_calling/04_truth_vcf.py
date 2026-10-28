"""Genomic (GRCh37) truth records for every simulated variant.

Simulated headers are ENST:c.<cDNA coordinates>. They are mapped back to COSMIC CDS coordinates by subtracting each
transcript's 5' UTR length (from the GTF), looked up in the CMC v101 GRCh37 table, and written as VCF records built
from the CMC genomic position and plus-strand alleles. Records are then normalized with bcftools norm.

Usage: python 04_truth_vcf.py <work_dir> <cmc_grch37.tsv> <genome.fa> <gtf> [<headers.parquet> <out_prefix>]

By default the simulated variants (included_variants.parquet) are written to truth_*. Passing a parquet with a
vcrs_header column (e.g. the full catalog in unique_mcrs_df.parquet) and an output prefix converts those instead.
"""
import os
import re
import subprocess
import sys
from collections import defaultdict

import pandas as pd
import pysam

work_dir, cmc_tsv, genome_fa, gtf = sys.argv[1:5]
headers_parquet = sys.argv[5] if len(sys.argv) > 5 else os.path.join(work_dir, "included_variants.parquet")
out_prefix = sys.argv[6] if len(sys.argv) > 6 else "truth"

# 5' UTR length per transcript = cDNA index of the first CDS base
exons, cds_bounds, strand = defaultdict(list), {}, {}
with open(gtf) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.split("\t", 8)
        if f[2] not in ("exon", "CDS"):
            continue
        tid = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        start, end = int(f[3]), int(f[4])
        strand[tid] = f[6]
        if f[2] == "exon":
            exons[tid].append((start, end))
        else:
            lo, hi = cds_bounds.get(tid, (start, end))
            cds_bounds[tid] = (min(lo, start), max(hi, end))

utr5 = {}
for tid, (lo, hi) in cds_bounds.items():
    ex = sorted(exons[tid], reverse=strand[tid] == "-")
    cds_start = lo if strand[tid] == "+" else hi
    offset = 0
    for s, e in ex:
        if s <= cds_start <= e:
            offset += (cds_start - s) if strand[tid] == "+" else (e - cds_start)
            break
        offset += e - s + 1
    utr5[tid] = offset

variants = pd.read_parquet(headers_parquet, columns=["vcrs_header"])
rows = []
for sim_header in variants["vcrs_header"]:
    for h in sim_header.split(";"):
        tid, hgvs = h.split(":", 1)
        if tid not in utr5:
            continue
        cds = re.sub(r"\d+", lambda m: str(int(m.group()) - utr5[tid]), hgvs.split(">")[0], count=2)
        if ">" in hgvs:
            cds += ">" + hgvs.split(">", 1)[1]
        rows.append((sim_header, tid, cds))
keys = pd.DataFrame(rows, columns=["vcrs_header", "tid", "cds"])

cmc = pd.read_csv(cmc_tsv, sep="\t", usecols=["ACCESSION_NUMBER", "Mutation CDS", "GENOMIC_WT_ALLELE_SEQ", "GENOMIC_MUT_ALLELE_SEQ",
                                               "Mutation genome position GRCh37"], dtype=str)
cmc["tid"] = cmc["ACCESSION_NUMBER"].str.split(".").str[0]
cmc = cmc.rename(columns={"Mutation CDS": "cds"}).dropna(subset=["Mutation genome position GRCh37"]).drop_duplicates(["tid", "cds"])
keys = keys.merge(cmc, on=["tid", "cds"], how="left")
print(f"simulated variants: {variants.shape[0]}, with a CMC genomic record: {keys.dropna(subset=['Mutation genome position GRCh37'])['vcrs_header'].nunique()}")

fa = pysam.FastaFile(genome_fa)
out_rows = []
for r in keys.dropna(subset=["Mutation genome position GRCh37"]).to_dict("records"):
    chrom, span = r["Mutation genome position GRCh37"].split(":")
    start, end = map(int, span.split("-"))
    wt = r["GENOMIC_WT_ALLELE_SEQ"] if isinstance(r["GENOMIC_WT_ALLELE_SEQ"], str) else ""
    mut = r["GENOMIC_MUT_ALLELE_SEQ"] if isinstance(r["GENOMIC_MUT_ALLELE_SEQ"], str) else ""
    if chrom not in fa.references:
        continue
    if wt and mut and len(wt) == len(mut):
        pos, ref, alt = start, wt, mut
    elif wt:  # deletion or delins: anchor on the preceding base
        anchor = fa.fetch(chrom, start - 2, start - 1).upper()
        pos, ref, alt = start - 1, anchor + wt, anchor + mut
    else:  # insertion between start and start + 1
        anchor = fa.fetch(chrom, start - 1, start).upper()
        pos, ref, alt = start, anchor, anchor + mut
    out_rows.append((chrom, pos, r["vcrs_header"], ref, alt))

vcf_raw = os.path.join(work_dir, f"{out_prefix}_raw.vcf")
with open(vcf_raw, "w") as fh:
    fh.write("##fileformat=VCFv4.2\n")
    for name, length in zip(fa.references, fa.lengths):
        fh.write(f"##contig=<ID={name},length={length}>\n")
    fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    order = {c: i for i, c in enumerate(fa.references)}
    for chrom, pos, vid, ref, alt in sorted(out_rows, key=lambda x: (order[x[0]], x[1])):
        fh.write(f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t.\tPASS\t.\n")
norm = os.path.join(work_dir, f"{out_prefix}_norm.vcf.gz")
subprocess.run(f"bcftools norm -f {genome_fa} -c w -m -any {vcf_raw} -Oz -o {norm} && bcftools index -t {norm}", shell=True, check=True)
print(f"truth records written: {len(out_rows)}")
