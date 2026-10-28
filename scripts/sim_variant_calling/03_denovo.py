"""vk denovo (STAR, GRCh37 r93) on the synthetic bulk RNA-seq reads. min_counts=1 keeps every candidate; read-support
thresholds are applied downstream from the per-record counts.

Usage: python 03_denovo.py <work_dir> <reference_dir>
"""
import os
import sys

import varseek as vk

work_dir, ref = sys.argv[1:3]
vk.denovo(
    inputs=os.path.join(work_dir, "synthetic_reads.fq"),
    sequences=os.path.join(ref, "Homo_sapiens.GRCh37.dna.primary_assembly.fa"),
    gtf=os.path.join(ref, "Homo_sapiens.GRCh37.87.gtf"),
    aligner="STAR",
    star_genome_index_dir=os.path.join(ref, "star_index_sjdb149"),
    star_alignment_prefix=os.path.join(work_dir, "denovo", "star_"),
    out_bam_dir=os.path.join(work_dir, "denovo", "bam"),
    output=os.path.join(work_dir, "denovo", "variants.vcf.gz"),
    output_tsv=os.path.join(work_dir, "denovo", "variants.tsv"),
    min_counts=1,
    read_length=150,
    technology="bulk",
    disable_baq=True,
    threads=32,
    verbose=1,
)
