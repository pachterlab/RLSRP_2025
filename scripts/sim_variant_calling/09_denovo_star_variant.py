"""vk denovo with STAR realignment under modified STAR settings, into a separate work directory (shared inputs symlinked),
for pushing through 05/06/07 unchanged.

Usage: python 09_denovo_star_variant.py <base_work_dir> <variant_work_dir> <reference_dir> <mnv_max_gap|none> "<star extra args>"
"""
import os
import sys

import varseek as vk

base, work_dir, ref = (os.path.abspath(p) for p in sys.argv[1:4])
mnv_max_gap = None if sys.argv[4] == "none" else int(sys.argv[4])
star_extra_args = sys.argv[5]
os.makedirs(os.path.join(work_dir, "denovo"), exist_ok=True)
for name in ("synthetic_reads.fq", "included_variants.parquet", "truth_atom.vcf.gz", "truth_norm.vcf.gz", "reference_alignment"):
    link = os.path.join(work_dir, name)
    if not os.path.lexists(link):
        os.symlink(os.path.join(base, name), link)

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
    mnv_max_gap=mnv_max_gap,
    star_extra_args=star_extra_args,
    threads=32,
    overwrite=True,
    verbose=1,
)
