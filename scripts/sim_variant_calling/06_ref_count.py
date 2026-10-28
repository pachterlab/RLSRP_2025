"""vk ref on the vk denovo candidates (GRCh37 genome coordinates; k=51, w=47 as for the genotyping reference) and vk count
of the synthetic reads against it, with the same kb settings as the genotyping run in Fig2_variant_simulation.ipynb
(mm, no union, no count-matrix cleaning, min_counts=1, so any pseudoaligned read counts as a detection).

Usage: python 06_ref_count.py <work_dir> <reference_dir>
"""
import os
import sys

import varseek as vk

work_dir, ref = sys.argv[1:3]
genome = os.path.join(ref, "Homo_sapiens.GRCh37.dna.primary_assembly.fa")
gtf = os.path.join(ref, "Homo_sapiens.GRCh37.87.gtf")
out_ref = os.path.join(work_dir, "vk_ref_out")
index, t2g = os.path.join(out_ref, "vcrs_index.idx"), os.path.join(out_ref, "vcrs_t2g.txt")
k, w = 51, 47

if not os.path.exists(index):
    vk.ref(
        variants=os.path.join(work_dir, "denovo", "variants.tsv"),
        sequences=genome,
        seq_id_column="seq_id",
        var_column="variant",
        gtf=gtf,
        w=w,
        k=k,
        alignment_to_reference_dna=genome,
        alignment_to_reference_gtf=gtf,
        reference_out_dir=os.path.join(work_dir, "reference_alignment"),
        out=out_ref,
        index_out=index,
        vcrs_t2g_out=t2g,
        save_variants_updated_dataframe=True,
        threads=32,
    )

vk.count(
    os.path.join(work_dir, "synthetic_reads.fq"),
    index=index,
    t2g=t2g,
    technology="bulk",
    parity="single",
    out=os.path.join(work_dir, "vk_count_out"),
    k=k,
    threads=32,
    mm=True,
    union=False,
    num=True,
    disable_fastqpp=True,
    disable_clean=True,
    min_counts=1,
)
