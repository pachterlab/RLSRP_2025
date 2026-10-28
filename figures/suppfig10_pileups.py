"""Supplementary Fig. S10 (simPileups): pileups of three indels detected by varseek and at most one other tool.

The manuscript panels are screenshots from NCBI Genome Workbench (manual visualization; not produced by code):
    Supp10a  ENST00000329758:c.677del                  (GRCh37 11:89537290 GG>G)
    Supp10b  ENST00000300305:c.975_977dup              (GRCh37 21:36231856 G>GATG)
    Supp10c  ENST00000372991:c.995_996insTCCAGCCCAGC   (GRCh37 6:41903760 G>GGCTGGGCTGGA)

The original panels were made from reads extracted by notebooks/Fig2_Fig3_Supp4_variant_simulation_aggregate.ipynb
("For visualization" section) out of the comparator tools' STAR BAM
/data/variant_simulation_alternative_tools/alignment/sample_Aligned.sortedByCoord.out.bam and
/data/simulated_data_output/synthetic_reads_updated.parquet. Those files exist only on the original analysis server.

This script regenerates equivalent per-variant BAMs from the locally available re-simulated reads
(scripts/sim_variant_calling/02_write_reads.py: same read parents, start positions and depths; sequencing errors and
strand re-drawn) aligned with STAR (GRCh37 r93, STAR 2.7.10b two-pass) by scripts/sim_variant_calling/03_denovo.py:
    varseek-examples/data/sim_variant_calling/denovo/star_Aligned.sortedByCoord.out.bam
Read names there are <vcrs_header>_<mutant|wt>_<j>, so all reads simulated for a variant are pulled out by name.
Outputs (for loading into Genome Workbench / IGV together with the GRCh37 primary assembly):
    data/Supp10/<variant>/reads_sorted.bam(.bai)       all mutant + WT reads simulated for the variant
    figures/output/Supp10/Supp10_read_placement.tsv     how many of those reads aligned within 1 kb of the variant
The screenshots themselves remain a manual step.

Usage (from the repo root):
    python figures/suppfig10_pileups.py [--bam P] [--threads N]
"""
import argparse
import os
import sys

import pandas as pd
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import DATA_DIR, out_dir_for  # noqa: E402

SIM_DIR = os.path.expanduser("~/Desktop/varseek-examples/data/sim_variant_calling")
VARIANTS = {  # vcrs_header -> (panel, chrom, pos) ; positions from truth_raw.vcf (04_truth_vcf.py, CMC v101 GRCh37)
    "ENST00000329758:c.677del": ("a", "11", 89537290),
    "ENST00000300305:c.975_977dup": ("b", "21", 36231856),
    "ENST00000372991:c.995_996insTCCAGCCCAGC": ("c", "6", 41903760),
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bam", default=os.path.join(SIM_DIR, "denovo", "star_Aligned.sortedByCoord.out.bam"))
    parser.add_argument("--included_variants", default=os.path.join(SIM_DIR, "included_variants.parquet"))
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()

    depths = pd.read_parquet(args.included_variants, columns=["vcrs_header", "number_of_reads_mutant", "number_of_reads_wt"]).set_index("vcrs_header")
    outs, writers = {}, {}
    src = pysam.AlignmentFile(args.bam, "rb", threads=args.threads)
    for header in VARIANTS:
        out = os.path.join(DATA_DIR, "Supp10", header.replace(":", "_").replace(".", "_"))
        os.makedirs(out, exist_ok=True)
        outs[header] = out
        writers[header] = pysam.AlignmentFile(os.path.join(out, "reads_unsorted.bam"), "wb", template=src)
    for read in src.fetch(until_eof=True):  # one pass over the whole BAM; read names are <vcrs_header>_<mutant|wt>_<j>
        header = read.query_name.rsplit("_", 2)[0]
        if header in writers:
            writers[header].write(read)
    for w in writers.values():
        w.close()

    rows = []
    for header, (panel, chrom, pos) in VARIANTS.items():
        unsorted, bam = os.path.join(outs[header], "reads_unsorted.bam"), os.path.join(outs[header], "reads_sorted.bam")
        pysam.sort("-o", bam, unsorted)
        pysam.index(bam)
        os.remove(unsorted)
        primary = [r for r in pysam.AlignmentFile(bam, "rb") if not (r.is_secondary or r.is_supplementary)]
        near = [r for r in primary if r.reference_name == chrom and r.reference_start - 1000 <= pos <= r.reference_end + 1000]  # alignment span (incl. introns) within 1 kb
        rows.append({"panel": f"Supp10{panel}", "variant": header, "chrom": chrom, "pos_GRCh37": pos,
                     "simulated_mutant_reads": int(depths.loc[header, "number_of_reads_mutant"]),
                     "simulated_wt_reads": int(depths.loc[header, "number_of_reads_wt"]),
                     "aligned_primary": len(primary), "aligned_within_1kb": len(near),
                     "mutant_aligned_within_1kb": sum("_mutant_" in r.query_name for r in near), "bam": bam})
        print(rows[-1])
    table = os.path.join(out_dir_for("Supp10"), "Supp10_read_placement.tsv")
    pd.DataFrame(rows).to_csv(table, sep="\t", index=False)
    print(f"wrote {table}")


if __name__ == "__main__":
    main()
