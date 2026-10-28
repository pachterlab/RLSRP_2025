"""Supplementary Fig. S11 (na12878Upset): UpSet plots of variant call overlap across callers on the NA12878
chromosome 20 benchmark, for all assessed calls (a) and false positive calls only (b).

Panels -> outputs (figures/output/SuppFig11/):
  a  SuppFig11a_all_calls_upset.pdf
  b  SuppFig11b_false_positives_upset.pdf
  SuppFig11_na12878_upset.pdf   both panels in one figure, exactly as in the manuscript's Figures/Supp11.pdf

Run from the repo root:  python figures/suppfig11_na12878_upset.py

Input: figures/source_data/na12878/happy_call_labels.tsv.gz -- per tool, every (POS, REF, ALT) call that hap.py
assessed inside the GIAB confident regions of chr20, with its hap.py decision (FORMAT/BD on the QUERY sample,
TP or FP; UNK calls outside the confident regions are dropped). Built by figures/na12878_benchmark.py from the
hap.py annotated VCFs (varseek: happy_output_seed_c2v10_k41_thr5_srr_pb_snpvaf25_indelvaf10/varseek_vs_giab_truth.vcf.gz;
callers: happy_output_per_tool/<tool>/<tool>_vs_giab_truth.vcf.gz), which come from
notebooks/Fig2_Supp7_NA12878.ipynb. See figures/na12878_benchmark.py for the upstream runs.

Plotting code is ported verbatim from the notebook's "Supplementary figure: call-set overlap" cell
(upsetplot 0.9.0, matplotlib 3.10). varseek genotyping (COSMIC) is excluded, as in the notebook.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from upsetplot import UpSet, from_contents  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import SOURCE_DATA_DIR, out_dir_for  # noqa: E402

# the notebook imported varseek, whose varseek.utils.visualization_utils sets these globally; set them here
# directly so the PDF matches without importing varseek (TrueType-embedded fonts, 450 dpi rasters).
plt.rcParams.update({"savefig.dpi": 450, "font.family": "DejaVu Sans", "pdf.fonttype": 42, "ps.fonttype": 42,
                     "figure.facecolor": "white", "savefig.transparent": False})

FIGURE = "SuppFig11"
LABELS_TSV = os.path.join(SOURCE_DATA_DIR, "na12878", "happy_call_labels.tsv.gz")
# notebook order: order_tools(happy_summaries) restricted to the upset callers; labels = TOOL_DISPLAY_NAMES
TOOLS = [("varseek", "varseek_denovo"), ("haplotypecaller", "gatk_haplotypecaller"), ("mutect2", "gatk_mutect2"),
         ("strelka2", "strelka2"), ("varscan", "varscan"), ("deepvariant", "deepvariant")]
UPSET_TOP = 15  # largest N intersections shown per panel; the tail is a long list of 1s

# upsetplot orders equal-sized intersections by first appearance of their elements (groupby(sort=False) on
# from_contents' output, whose row order follows Python set iteration, i.e. the per-process string hash seed) and
# then an unstable sort, so ties came out in an arbitrary order in the notebook run. Pin the order the manuscript
# shows: panel (b) has three intersections of size 17. Any tie not listed is ordered by membership pattern.
TIE_ORDER = {
    "b": [{"varseek_denovo", "strelka2", "varscan"},
          {"varseek_denovo", "strelka2"},
          {label for _, label in TOOLS}],
}


def load_sets():
    df = pd.read_csv(LABELS_TSV, sep="\t", dtype={"POS": str})
    all_sets, fp_sets = {}, {}
    for tool, label in TOOLS:
        sub = df[df["tool"] == tool]
        keys = list(zip(sub["POS"], sub["REF"], sub["ALT"]))
        all_sets[label] = set(keys)
        fp_sets[label] = {k for k, bd in zip(keys, sub["BD"]) if bd == "FP"}
        print(f"{label:24s} assessed {len(all_sets[label]):>7,}   FP {len(fp_sets[label]):>6,}")
    shared = sum(1 for k in fp_sets["varseek_denovo"] if any(k in s for n, s in fp_sets.items() if n != "varseek_denovo"))
    n = len(fp_sets["varseek_denovo"])
    print(f"varseek FPs also called by >=1 other tool: {shared:,}/{n:,} ({100 * shared / n:.1f}%)")
    return all_sets, fp_sets


def pin_ties(upset, tie_order):
    """Reorder equal-sized intersections of an UpSet object according to tie_order (list of member-name sets)."""
    inter = upset.intersections
    names = list(inter.index.names)
    members = [frozenset(n for n, present in zip(names, idx) if present) for idx in inter.index]
    rank = {frozenset(m): i for i, m in enumerate(tie_order)}
    # unlisted ties: deterministic order by membership pattern (independent of the hash seed)
    keys = [(-v, rank.get(m, len(rank)), tuple(not p for p in idx)) for v, m, idx in zip(inter.values, members, inter.index)]
    upset.intersections = inter.iloc[sorted(range(len(inter)), key=lambda i: keys[i])]


def draw(fig, contents, title, letter):
    upset = UpSet(from_contents(contents), subset_size="count", show_counts=True,
                  sort_by="cardinality", sort_categories_by="-input",
                  max_subset_rank=UPSET_TOP, totals_plot_elements=3,
                  element_size=None, facecolor="#444444")
    pin_ties(upset, TIE_ORDER.get(letter, []))
    axes = upset.plot(fig=fig)
    axes["intersections"].set_yscale("log")  # one bar dwarfs the rest on both panels
    axes["intersections"].set_ylabel("variants", fontsize=9)
    axes["totals"].set_xlabel("total", fontsize=9)
    fig.suptitle(title, fontsize=12, y=1.0)
    fig.text(0.004, 1.0, letter, fontsize=15, fontweight="bold", va="top")


def main():
    all_sets, fp_sets = load_sets()
    out = out_dir_for(FIGURE)
    panels = [(all_sets, "All variant calls", "a", "SuppFig11a_all_calls_upset.pdf"),
              (fp_sets, "False positives only", "b", "SuppFig11b_false_positives_upset.pdf")]

    # combined figure, identical layout to the notebook (= manuscript Figures/Supp11.pdf)
    fig = plt.figure(figsize=(13.5, 10))
    subfigs = fig.subfigures(2, 1, hspace=0.10)
    for subfig, (contents, title, letter, _) in zip(subfigs, panels):
        draw(subfig, contents, title, letter)
    path = os.path.join(out, "SuppFig11_na12878_upset.pdf")
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    print("wrote", path)

    # individual panels (same size as one half of the combined figure)
    for contents, title, letter, name in panels:
        fig = plt.figure(figsize=(13.5, 5))
        draw(fig, contents, title, letter)
        path = os.path.join(out, name)
        fig.savefig(path, bbox_inches="tight")
        plt.close(fig)
        print("wrote", path)


if __name__ == "__main__":
    main()
