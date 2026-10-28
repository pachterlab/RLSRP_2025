"""Fig. 2: recall vs. variant read depth on the synthetic bulk RNA-seq data (a: substitutions, b: indels) and
precision vs. recall on GIAB NA12878 chr20 (c). Ported unchanged (plotting code) from scripts/plot_fig3_recall.py
(named for an older figure numbering), which produced Figures/Fig2.pdf of the manuscript.

Panels produced (one composite PDF, as in the manuscript):
    figures/output/Fig2/Fig2abc_recall_precision.pdf

(a-b) follow plot_recall_stratified_by_depth in RLSRP_2025/visualization_utils.py; (c) follows the hap.py scatter in
notebooks/Fig2_Supp7_NA12878.ipynb. varseek genotyping is drawn with squares and varseek variant calling with circles.

Inputs
------
1. unique_mcrs_df.parquet (374 MB; varseek genotyping + the 5 alignment-based callers on the synthetic data; columns
   number_of_reads_mutant, vcrs_variant_type, TP_<tool>, FN_<tool>)
   Box: https://caltech.box.com/shared/static/8r5hm12muvphr9msui6u5uiip2bq16nm.parquet -> data/Fig2/unique_mcrs_df.parquet
   (the same file/URL that notebooks/Fig2_Fig3_Supp4_variant_simulation_aggregate.ipynb downloads in its cell 7).
   Upstream (long, not re-run): notebooks/Fig2_variant_simulation.ipynb (vk sim + vk ref/count genotyping), then
   scripts/run_{gatk_haplotypecaller,gatk_mutect2,strelka,varscan,deepvariant}_for_benchmarking.py with the arguments
   listed in markdown cell 1 of the aggregate notebook (each adds its TP/FP/FN/TN/AD columns to unique_mcrs_df).
2. count_matched.parquet (6 MB; varseek variant calling on the synthetic data, column AO_count = vk count reads assigned
   to the vk denovo call(s) reproducing each simulated variant)
   figures/source_data/synthetic/count_matched.parquet (tracked copy of
   varseek-examples/data/sim_variant_calling/mnv0/count_matched.parquet). A simulated variant is detected when AO_count >= 1.
   Upstream (long, not re-run), scripts/sim_variant_calling/ with W=data/sim_variant_calling, R=GRCh37 r93 reference dir
   (genome fa, GRCh37.87 gtf, cdna fa, STAR index star_index_sjdb149), CMC=CMC v101 GRCh37 tsv:
       python 01_build_read_parents.py data/Fig2/unique_mcrs_df.parquet $R/Homo_sapiens.GRCh37.cdna.all.fa $W
       python 02_write_reads.py $W $R/Homo_sapiens.GRCh37.cdna.all.fa
       python 03_denovo.py $W $R                       # STAR alignment + vk denovo (no MNV merging)
       python 04_truth_vcf.py $W $CMC $R/Homo_sapiens.GRCh37.dna.primary_assembly.fa $R/Homo_sapiens.GRCh37.87.gtf
       python 05_match_denovo.py $W $R/...dna.primary_assembly.fa
       python 06_ref_count.py $W $R && python 07_match_count.py $W $R/...dna.primary_assembly.fa
           # -> $W/count_matched.parquet = "without the mnv option" (indel recall 75.3% at depth >= 3)
       python 08_denovo_from_bam.py $W $W/mnv0 $R 0    # vk denovo on the step-03 STAR BAM with mnv_max_gap=0
       python 05_match_denovo.py $W/mnv0 $R/...dna.primary_assembly.fa
       python 06_ref_count.py $W/mnv0 $R && python 07_match_count.py $W/mnv0 $R/...dna.primary_assembly.fa
           # -> $W/mnv0/count_matched.parquet  (used here; 4,440,318 vk denovo candidates as in Methods)
   (09_denovo_star_variant.py -> mnv0_star/ is an alternative STAR-settings run that is NOT used in the manuscript.)
3. happy_all_tools_summary.csv (hap.py summary for NA12878 chr20, all tools; rows with type == "ALL" are plotted)
   default figures/source_data/na12878/happy_all_tools_summary.csv (produced by the NA12878 figure script); if that is
   missing, falls back to varseek-examples/data/na12878_chr20/happy_output_seed_c2v10_k41_thr5_srr_pb_snpvaf25_indelvaf10/
   (byte-identical). This thr5 / indel-VAF-0.10 run is the one in Figures/Fig2.pdf and the Results text (varseek 95.37%
   recall / 98.75% precision); the thr4 / indel-VAF-0.20 run (95.55 / 98.72) does NOT reproduce the published panel.

Verified: with these inputs the output PDF's content streams are identical to the manuscript's Figures/Fig2.pdf.

Usage (from the repo root):
    python figures/fig2_recall_precision.py [--unique_mcrs_df P] [--happy_csv P] [--count_matched P] [--out P]
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 7,
                     "axes.labelsize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.linewidth": 0.8})

# legend label -> (color, marker); order sets legend order
STYLE = {
    "varseek_variant_calling": ("#f08925", "o"),
    "varseek_genotyping (cosmic)": ("#f08925", "s"),
    "gatk_haplotypecaller": ("#2ca02c", "o"),
    "gatk_mutect2": ("#1f77b4", "o"),
    "strelka2": ("#d62728", "o"),
    "varscan": ("#9467bd", "o"),
    "deepvariant": ("#8c564b", "o"),
}
# synthetic-data column suffix -> legend label (varseek was run in genotyping mode on the synthetic data)
SYNTHETIC_TOOLS = {
    "varseek": "varseek_genotyping (cosmic)",
    "gatk_mutect2": "gatk_mutect2",
    "gatk_haplotypecaller": "gatk_haplotypecaller",
    "strelka2": "strelka2",
    "varscan": "varscan",
    "deepvariant": "deepvariant",
}
# hap.py tool id -> legend label
HAPPY_TOOLS = {
    "varseek": "varseek_variant_calling",
    "varseek_cosmic": "varseek_genotyping (cosmic)",
    "haplotypecaller": "gatk_haplotypecaller",
    "mutect2": "gatk_mutect2",
    "strelka2": "strelka2",
    "varscan": "varscan",
    "deepvariant": "deepvariant",
}
DEPTHS = [1, 2, 3, 4, 5, 6, 7, 8, 16, 32, 64, 128, 256]


def recall_by_depth(df, tool):
    grouped = df.groupby("number_of_reads_mutant")[[f"TP_{tool}", f"FN_{tool}"]].sum()
    grouped = grouped.reindex(DEPTHS)
    total = grouped[f"TP_{tool}"] + grouped[f"FN_{tool}"]
    return (grouped[f"TP_{tool}"] / total.replace(0, np.nan)).values


def draw_recall_panel(ax, df, variant_calling_df, title):
    hits = variant_calling_df.assign(hit=variant_calling_df["AO_count"] >= 1).groupby("number_of_reads_mutant")["hit"].mean()
    color, marker = STYLE["varseek_variant_calling"]
    ax.plot(DEPTHS, hits.reindex(DEPTHS).values, marker=marker, ms=3.2, lw=1.0, color=color, alpha=0.85, zorder=4)
    for tool, label in SYNTHETIC_TOOLS.items():
        color, marker = STYLE[label]
        ax.plot(DEPTHS, recall_by_depth(df, tool), marker=marker, ms=3.2 if marker == "o" else 3.0, lw=1.0,
                color=color, alpha=0.85, label=label, zorder=4 if tool == "varseek" else 3)
    ax.set_xscale("log", base=2)
    ax.set_xticks([2 ** i for i in range(0, 9)])
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_ylim(0, 1.03)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.grid(axis="both", linestyle="--", alpha=0.3)
    ax.set_xlabel("Variant read depth")
    ax.set_ylabel("Recall")
    ax.set_title(title, fontsize=7.5)


def draw_happy_panel(ax, summary):
    summary = summary.loc[summary["type"] == "ALL"].set_index("tool")
    for tool, label in HAPPY_TOOLS.items():
        if tool not in summary.index:
            continue
        color, marker = STYLE[label]
        ax.scatter(summary.loc[tool, "recall_%"], summary.loc[tool, "precision_%"], s=26 if marker == "o" else 24,
                   marker=marker, color=color, edgecolors="white", linewidths=0.5, zorder=3)
    ax.set_xlim(79, 100)
    ax.set_ylim(96.5, 100)
    ax.set_xlabel("Recall (%)")
    ax.set_ylabel("Precision (%)")
    ax.set_title("GIAB NA12878 chr20, SNVs + indels", fontsize=7.5)
    ax.grid(alpha=0.3)


def ensure_valid_parquet(path, url, download):
    """Download path from url if missing or not a readable parquet (an interrupted download leaves a truncated file)."""
    import os
    import pyarrow.parquet as pq
    if os.path.isfile(path):
        try:
            pq.ParquetFile(path)
            return path
        except Exception:
            print(f"{path} is not a valid parquet file (truncated download?); re-downloading")
            os.remove(path)
    return download(url, path)


def main(parquet, happy_csv, variant_calling_parquet, out_file):
    columns = ["number_of_reads_mutant", "vcrs_variant_type"] + [f"{m}_{t}" for t in SYNTHETIC_TOOLS for m in ("TP", "FN")]
    df = pd.read_parquet(parquet, columns=columns)
    substitution_df = df.loc[df["vcrs_variant_type"] == "substitution"]
    indel_df = df.loc[df["vcrs_variant_type"] != "substitution"]
    vc = pd.read_parquet(variant_calling_parquet, columns=["number_of_reads_mutant", "vcrs_variant_type", "AO_count"])
    vc_substitution = vc.loc[vc["vcrs_variant_type"] == "substitution"]
    vc_indel = vc.loc[vc["vcrs_variant_type"] != "substitution"]

    fig = plt.figure(figsize=(7.0, 2.45))
    axes = [fig.add_axes([0.07, 0.34, 0.25, 0.57]), fig.add_axes([0.40, 0.34, 0.25, 0.57]), fig.add_axes([0.73, 0.34, 0.25, 0.57])]
    draw_recall_panel(axes[0], substitution_df, vc_substitution, "Substitutions")
    draw_recall_panel(axes[1], indel_df, vc_indel, "Indels")
    draw_happy_panel(axes[2], pd.read_csv(happy_csv))

    for ax, letter in zip(axes, "abc"):
        fig.text(ax.get_position().x0 - 0.068, 0.995, letter, fontsize=15, family="Arial", va="top")

    handles = [Line2D([0], [0], marker=marker, color=color, lw=1.0, ms=3.6 if marker == "o" else 3.4, label=label)
               for label, (color, marker) in STYLE.items()]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.52, 0.0), ncol=4, frameon=False, fontsize=7,
               handlelength=1.8, handletextpad=0.4, columnspacing=1.6, labelspacing=0.5)
    fig.savefig(out_file)
    print(f"wrote {out_file}")


def print_recall_summary(variant_calling_parquet, parquet):
    """Recompute the synthetic-data recall numbers quoted in the Results text."""
    vc = pd.read_parquet(variant_calling_parquet, columns=["number_of_reads_mutant", "vcrs_variant_type", "AO_count"])
    vc = vc.loc[vc["number_of_reads_mutant"].isin(DEPTHS)].assign(hit=lambda d: d["AO_count"] >= 1)
    kinds = {"substitutions": vc["vcrs_variant_type"] == "substitution", "indels": vc["vcrs_variant_type"] != "substitution",
             "insertions": vc["vcrs_variant_type"] == "insertion"}
    print("varseek variant calling recall (count_matched.parquet):")
    for name, mask in kinds.items():
        sub = vc.loc[mask]
        ge3 = sub.loc[sub["number_of_reads_mutant"] >= 3]
        per_depth = ge3.groupby("number_of_reads_mutant")["hit"].mean()
        d1, d2 = (sub.loc[sub["number_of_reads_mutant"] == d, "hit"].mean() for d in (1, 2))
        print(f"  {name:13s} depth>=3 {100 * ge3['hit'].mean():.1f}%  per-depth(>=3) {100 * per_depth.min():.1f}-{100 * per_depth.max():.1f}%"
              f"  depth1 {100 * d1:.1f}%  depth2 {100 * d2:.1f}%")
    df = pd.read_parquet(parquet, columns=["number_of_reads_mutant", "vcrs_variant_type"] + [f"{m}_{t}" for t in SYNTHETIC_TOOLS for m in ("TP", "FN")])
    sub = df.loc[df["vcrs_variant_type"] == "substitution"]
    best = max(np.nanmin(recall_by_depth(sub, t)[DEPTHS.index(16):]) for t in SYNTHETIC_TOOLS if t != "varseek")
    print(f"  best alignment-based tool, substitution recall at depth >= 16 (min over depths): {100 * best:.1f}%")


if __name__ == "__main__":
    import argparse
    import os

    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from _common import DATA_DIR, SOURCE_DATA_DIR, download, out_dir_for

    UNIQUE_MCRS_DF_URL = "https://caltech.box.com/shared/static/8r5hm12muvphr9msui6u5uiip2bq16nm.parquet"
    HAPPY_DEFAULT = os.path.join(SOURCE_DATA_DIR, "na12878", "happy_all_tools_summary.csv")
    HAPPY_FALLBACK = os.path.expanduser("~/Desktop/varseek-examples/data/na12878_chr20/"
                                        "happy_output_seed_c2v10_k41_thr5_srr_pb_snpvaf25_indelvaf10/happy_all_tools_summary.csv")

    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--unique_mcrs_df", default=os.path.join(DATA_DIR, "Fig2", "unique_mcrs_df.parquet"))
    parser.add_argument("--happy_csv", default=HAPPY_DEFAULT)
    parser.add_argument("--count_matched", default=os.path.join(SOURCE_DATA_DIR, "synthetic", "count_matched.parquet"))
    parser.add_argument("--out", default=os.path.join(out_dir_for("Fig2"), "Fig2abc_recall_precision.pdf"))
    args = parser.parse_args()

    if args.unique_mcrs_df == os.path.join(DATA_DIR, "Fig2", "unique_mcrs_df.parquet"):
        ensure_valid_parquet(args.unique_mcrs_df, UNIQUE_MCRS_DF_URL, download)
    if not os.path.isfile(args.happy_csv) and args.happy_csv == HAPPY_DEFAULT:
        print(f"WARNING: {HAPPY_DEFAULT} not found (written by the NA12878 figure script); using {HAPPY_FALLBACK}")
        args.happy_csv = HAPPY_FALLBACK
    main(args.unique_mcrs_df, args.happy_csv, args.count_matched, args.out)
    print_recall_summary(args.count_matched, args.unique_mcrs_df)
