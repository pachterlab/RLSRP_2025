"""Supplementary figure: precision vs. reported ALT read depth (AD ALT) on the synthetic bulk RNA-seq data for
substitutions (a), deletions (b), and insertions including duplications (c).

Follows plot_precision_stratified_by_ad_alt in RLSRP_2025/visualization_utils.py (bins [1,3), [3,6), ..., 100+, precision
= TP / (TP + FP) over catalog variants whose reported AD ALT falls in the bin). varseek genotyping is the `varseek` column
of unique_mcrs_df.parquet; varseek variant calling comes from sim_variant_calling/10_catalog_match.py. Styling matches Fig2.

Usage: python plot_supp_precision_by_ad_alt.py <unique_mcrs_df.parquet> <catalog_matched.parquet> <out.pdf>
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 7,
                     "axes.labelsize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.linewidth": 0.8})

# column suffix -> (legend label, color, marker); order sets legend order
TOOLS = {
    "varseek_variant_calling": ("varseek_variant_calling", "#f08925", "o"),
    "varseek": ("varseek_genotyping (cosmic)", "#f08925", "s"),
    "gatk_haplotypecaller": ("gatk_haplotypecaller", "#2ca02c", "o"),
    "gatk_mutect2": ("gatk_mutect2", "#1f77b4", "o"),
    "strelka2": ("strelka2", "#d62728", "o"),
    "varscan": ("varscan", "#9467bd", "o"),
    "deepvariant": ("deepvariant", "#8c564b", "o"),
}
BINS = [1, 3, 6, 10, 20, 50, 100, float("inf")]
BIN_LABELS = ["1-2", "3-5", "6-9", "10-19", "20-49", "50-99", "100+"]


def precision_by_bin(df, tool):
    ad_alt = pd.to_numeric(df[f"AD_ALT_{tool}"], errors="coerce")
    binned = pd.cut(ad_alt, bins=BINS, right=False)
    grouped = df.groupby(binned, observed=False)[[f"TP_{tool}", f"FP_{tool}"]].sum()
    total = grouped[f"TP_{tool}"] + grouped[f"FP_{tool}"]
    return (grouped[f"TP_{tool}"] / total.replace(0, np.nan)).values


def draw_panel(ax, df, title):
    x = np.arange(len(BIN_LABELS))
    for tool, (label, color, marker) in TOOLS.items():
        ax.plot(x, precision_by_bin(df, tool), marker=marker, ms=3.2 if marker == "o" else 3.0, lw=1.0, color=color,
                alpha=0.85, zorder=4 if tool.startswith("varseek") else 3)
    ax.set_xticks(x)
    ax.set_xticklabels(BIN_LABELS, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_ylim(0, 1.03)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.grid(axis="both", linestyle="--", alpha=0.3)
    ax.set_xlabel("Variant reads detected (AD ALT)")
    ax.set_ylabel("Precision")
    ax.set_title(title, fontsize=7.5)


def main(unique_parquet, catalog_parquet, out_file):
    tools = [t for t in TOOLS if t != "varseek_variant_calling"]
    columns = ["vcrs_header", "vcrs_variant_type"] + [f"{m}_{t}" for t in tools for m in ("TP", "FP", "AD_ALT")]
    df = pd.read_parquet(unique_parquet, columns=columns)
    vc = pd.read_parquet(catalog_parquet, columns=["vcrs_header"] + [f"{m}_varseek_variant_calling" for m in ("TP", "FP", "AD_ALT")])
    df = df.merge(vc, on="vcrs_header", how="left", validate="one_to_one")

    panels = [
        (df.loc[df["vcrs_variant_type"] == "substitution"], "Substitutions"),
        (df.loc[df["vcrs_variant_type"] == "deletion"], "Deletions"),
        (df.loc[df["vcrs_variant_type"].isin(["insertion", "duplication"])], "Insertions"),
    ]
    fig = plt.figure(figsize=(7.0, 2.6))
    axes = [fig.add_axes([0.07, 0.40, 0.25, 0.51]), fig.add_axes([0.40, 0.40, 0.25, 0.51]), fig.add_axes([0.73, 0.40, 0.25, 0.51])]
    for ax, (sub, title) in zip(axes, panels):
        draw_panel(ax, sub, title)
    for ax, letter in zip(axes, "abc"):
        fig.text(ax.get_position().x0 - 0.068, 0.995, letter, fontsize=15, family="Arial", va="top")

    handles = [Line2D([0], [0], marker=marker, color=color, lw=1.0, ms=3.6 if marker == "o" else 3.4, label=label)
               for label, color, marker in TOOLS.values()]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.52, 0.0), ncol=4, frameon=False, fontsize=7,
               handlelength=1.8, handletextpad=0.4, columnspacing=1.6, labelspacing=0.5)
    fig.savefig(out_file)


if __name__ == "__main__":
    main(*sys.argv[1:4])
