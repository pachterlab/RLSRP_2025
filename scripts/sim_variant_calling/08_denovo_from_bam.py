"""vk denovo from the STAR BAM of 03_denovo.py, writing into a separate work directory so that a parameter variant
(e.g. mnv_max_gap=0) can be pushed through 06_ref_count.py and 07_match_count.py unchanged. Shared inputs are symlinked.

Usage: python 08_denovo_from_bam.py <base_work_dir> <variant_work_dir> <reference_dir> [mnv_max_gap]
"""
import os
import sys

import varseek as vk

base, work_dir, ref = (os.path.abspath(p) for p in sys.argv[1:4])
mnv_max_gap = int(sys.argv[4]) if len(sys.argv) > 4 else None
os.makedirs(os.path.join(work_dir, "denovo"), exist_ok=True)
for name in ("synthetic_reads.fq", "included_variants.parquet", "truth_atom.vcf.gz", "truth_norm.vcf.gz", "reference_alignment"):
    link = os.path.join(work_dir, name)
    if not os.path.lexists(link):
        os.symlink(os.path.join(base, name), link)

vk.denovo(
    inputs=os.path.join(base, "denovo", "star_Aligned.sortedByCoord.out.bam"),
    sequences=os.path.join(ref, "Homo_sapiens.GRCh37.dna.primary_assembly.fa"),
    gtf=os.path.join(ref, "Homo_sapiens.GRCh37.87.gtf"),
    aligner="STAR",
    output=os.path.join(work_dir, "denovo", "variants.vcf.gz"),
    output_tsv=os.path.join(work_dir, "denovo", "variants.tsv"),
    min_counts=1,
    read_length=150,
    technology="bulk",
    mnv_max_gap=mnv_max_gap,
    threads=32,
    overwrite=True,
    verbose=1,
)
