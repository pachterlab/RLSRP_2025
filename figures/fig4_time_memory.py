"""Fig. 4 (runtime and peak memory vs. number of reads), both manuscript columns.

Panels (written as one two-panel PDF, as in the manuscript Figures/Fig4.pdf)
    a  runtime (log y) vs. reads   -> figures/output/Fig4/Fig4ab_runtime_and_memory.pdf
    b  peak memory vs. reads       -> (same file)
Also prints the 256M-read values quoted in Results ("varseek is fast and memory-efficient").

Usage (from the repo root; no arguments needed):
    python figures/fig4_time_memory.py [report.txt STAR.txt varseek_runtime_scaling.json out.pdf]

Inputs + provenance
    data/Fig2/time_and_memory_benchmarking_report.txt  (Box sb9zr167i86ddf4e5h0rpi2wy2ptyula.txt, downloaded if missing)
        varseek genotyping (vk count), GATK HaplotypeCaller, GATK Mutect2, Strelka2, VarScan, DeepVariant on the
        synthetic COSMIC bulk RNA-seq reads, 1/4/16/64/256/1024M reads, 16 threads (HC/Mutect2/VarScan up to 256M).
        Variant-calling step only; the STAR+indexing time is added below. Any `varseek_denovo` lines (present in some
        local copies, not on Box) are ignored -- that series comes from the json.
    data/Fig2/STAR_time_and_memory.txt  (Box 992hmlis9jc6pz6s6u1xneiel0lzvbnn.txt, downloaded if missing)
        STAR alignment runtime/peak memory and BAM indexing runtime per read count. Runtime of every
        alignment-based caller = caller + STAR + BAM indexing ("aligned and unmapped, for GATK" line); memory = caller
        peak only; the STAR dashed line in (b) is the mean STAR peak across read counts.
    figures/source_data/time_memory/varseek_runtime_scaling.json  (copy of
        varseek-examples/data/na12878_timing/varseek_runtime_scaling.json)
        varseek variant calling (vk denovo with Bowtie2 -> vk ref -> vk count) on single-end NA12878 chr20 R1 reads
        subsampled/oversampled with fastQpick. Runtime = varseek_total_seconds_excl_alignment +
        vk_denovo.alignment_seconds (i.e. all three steps including Bowtie2); memory = max peak RSS of the three steps.

Upstream long runs (documented, NOT re-run; time/memory benchmarks are assumed correct)
    report + STAR txt:  python scripts/benchmark_varseek_count_time_and_memory.py
        (no CLI: tools_to_benchmark, number_of_reads_list=[1,4,16,64,256,1024], threads=16, output_dir=data/Fig2 are
        set in-file; it simulates reads with vk sim, aligns with STAR, then times each caller through
        varseek.utils.report_time_and_memory_of_script on scripts/run_varseek_count_for_benchmarking.py,
        run_gatk_haplotypecaller/run_gatk_mutect2/run_strelka/run_varscan/run_deepvariant_for_benchmarking.py
        with --skip_accuracy_analysis; requires the vk ref COSMIC index from scripts/run_varseek_ref_for_benchmarking.py)
    json:  python -u varseek_time.py > logs/varseek_time.log 2>&1   (in varseek-examples; ported here as
        scripts/benchmark_varseek_variant_calling_time_and_memory.py, see its docstring)
"""
import os
import json
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import DATA_DIR, SOURCE_DATA_DIR, download, out_dir_for  # noqa: E402

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans"})

runtime_pattern = re.compile(r"([\w\s]+)\s(\d+)\sreads\s\d+\sthreads\sRuntime:\s(\d+(?:\.\d+)?)\sminutes,\s([\d.]+)\sseconds")
memory_pattern = re.compile(r"([\w\s]+)\s(\d+)\sreads\s\d+\sthreads\sPeak memory usage:\s([\d.]+)\s(GB|MB)")
bam_runtime_pattern = re.compile(r"BAM indexing runtime(?:\s\(aligned and unmapped, for GATK\))? for (\d+) reads: (\d+)\.0 minutes, ([\d.]+) seconds")

# report name -> (legend label, color, marker); order sets legend order
TOOLS = {
    "varseek_denovo": ("varseek_variant_calling", "#f08925", "o"),
    "varseek": ("varseek_genotyping", "#f08925", "s"),
    "gatk_haplotypecaller": ("gatk_haplotypecaller", "#2ca02c", "o"),
    "gatk_mutect2": ("gatk_mutect2", "#1f77b4", "o"),
    "strelka2": ("strelka2", "#d62728", "o"),
    "varscan": ("varscan", "#9467bd", "o"),
    "deepvariant": ("deepvariant", "#8c564b", "o"),
}


def parse_line(line, pattern_runtime=runtime_pattern, pattern_memory=memory_pattern):
    m = pattern_runtime.match(line)
    if m:
        tool, reads, minutes, seconds = m.groups()
        return tool, int(reads), "Runtime", round((int(float(minutes)) * 60 + float(seconds)) / 60, 2)
    m = pattern_memory.match(line)
    if m:
        tool, reads, value, unit = m.groups()
        return tool, int(reads), "Memory", round(float(value) if unit == "GB" else float(value) / 1024, 2)
    return None


def load_variant_calling(scaling_json, reads):
    results = json.load(open(scaling_json))["results"]
    rows = []
    for n in reads:
        r = results[str(n)]
        assert r["status"] == "ok", (n, r["status"])
        alignment = r["vk_denovo"]["alignment_seconds"] / 60
        rows.append(("varseek_denovo", n, "Runtime", r["varseek_total_seconds_excl_alignment"] / 60, alignment))
        rows.append(("varseek_denovo", n, "Memory", r["varseek_peak_rss_bytes"] / 1024 ** 3, 0.0))
    return pd.DataFrame(rows, columns=["Tool", "Reads", "Metric", "Value_variant_calling", "Value_alignment"])


def load(report_file, star_file, scaling_json):
    rows = [r for r in map(parse_line, open(report_file)) if r]
    df = pd.DataFrame(rows, columns=["Tool", "Reads", "Metric", "Value_variant_calling"])
    df = df.loc[df["Tool"] != "varseek_denovo"]  # replaced by the timing sweep below, which also has alignment time and memory

    star_rows = []
    for line in open(star_file):
        r = parse_line(line)
        if r:
            star_rows.append((r[1], r[2], r[3]))
            continue
        m = bam_runtime_pattern.match(line)
        if m:
            reads, minutes, seconds = m.groups()
            star_rows.append((int(reads), "Runtime", round((int(float(minutes)) * 60 + float(seconds)) / 60, 2)))
    star = pd.DataFrame(star_rows, columns=["Reads", "Metric", "Value_alignment"]).groupby(["Reads", "Metric"], as_index=False).sum()

    df = df.merge(star, on=["Reads", "Metric"], how="left")
    df.loc[df["Tool"] == "varseek", "Value_alignment"] = 0
    df = pd.concat([df, load_variant_calling(scaling_json, sorted(df["Reads"].unique()))], ignore_index=True)
    df["Value_total"] = df["Value_variant_calling"]
    is_runtime = df["Metric"] == "Runtime"
    df.loc[is_runtime, "Value_total"] = df.loc[is_runtime, "Value_alignment"] + df.loc[is_runtime, "Value_variant_calling"]
    df["Reads"] = df["Reads"] / 1_000_000
    star_memory_mean = star.loc[star["Metric"] == "Memory", "Value_alignment"].mean()
    return df, star_memory_mean


def draw_panel(ax, df, metric, ylabel, title, y_thresholds=None, log_y=False):
    df = df.loc[df["Metric"] == metric]
    for tool, (label, color, marker) in TOOLS.items():
        sub = df.loc[df["Tool"] == tool].sort_values("Reads")
        if sub.empty:
            continue
        ax.plot(sub["Reads"], sub["Value_total"], marker=marker, ms=4.5 if marker == "o" else 4.2, lw=1.2, color=color, label=label, zorder=3)
    ax.set_xscale("log", base=10)
    if log_y:
        ax.set_yscale("log", base=10)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:g}"))
    ax.set_xticks(sorted(df["Reads"].unique()))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{int(x)}"))
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.grid(which="major", axis="y", linestyle="--", linewidth=0.6, color="gray", alpha=0.6)
    ax.set_xlabel("Number of reads (millions)")
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=8)
    for key, value in (y_thresholds or {}).items():
        ax.axhline(y=value, color="gray", linestyle="--", lw=0.9)
        ax.text(ax.get_xlim()[1] / 1.08, value + 0.3, key, color="gray", ha="right", va="bottom", fontsize=7)


REPORT_URL = "https://caltech.box.com/shared/static/sb9zr167i86ddf4e5h0rpi2wy2ptyula.txt"
STAR_URL = "https://caltech.box.com/shared/static/992hmlis9jc6pz6s6u1xneiel0lzvbnn.txt"
DEFAULT_REPORT = os.path.join(DATA_DIR, "Fig2", "time_and_memory_benchmarking_report.txt")
DEFAULT_STAR = os.path.join(DATA_DIR, "Fig2", "STAR_time_and_memory.txt")
DEFAULT_JSON = os.path.join(SOURCE_DATA_DIR, "time_memory", "varseek_runtime_scaling.json")


def report_values(df, star_memory_mean, reads=256):
    """Print the numbers quoted in the Results paragraph."""
    at = df.loc[df["Reads"] == reads]
    rt = at.loc[at["Metric"] == "Runtime"].set_index("Tool")
    print(f"\nRuntime at {reads}M reads (minutes; total = alignment + calling):")
    for tool, row in rt.sort_values("Value_total").iterrows():
        print(f"  {TOOLS[tool][0]:<26} total {row['Value_total']:7.1f}  (alignment {row['Value_alignment']:6.1f})")
    mem = df.loc[df["Metric"] == "Memory"]
    print("\nPeak memory (GB), max over read counts; min-max at >=16M reads:")
    for tool in TOOLS:
        m = mem.loc[mem["Tool"] == tool]
        big = m.loc[m["Reads"] >= 16, "Value_total"]
        print(f"  {TOOLS[tool][0]:<26} max {m['Value_total'].max():5.2f}   >=16M: {big.min():5.2f}-{big.max():5.2f}")
    print(f"  STAR alignment mean peak {star_memory_mean:.2f} GB\n")


def main(report_file=DEFAULT_REPORT, star_file=DEFAULT_STAR, scaling_json=DEFAULT_JSON,
         out_file=os.path.join(out_dir_for("Fig4"), "Fig4ab_runtime_and_memory.pdf")):
    if report_file == DEFAULT_REPORT:
        download(REPORT_URL, report_file)
    if star_file == DEFAULT_STAR:
        download(STAR_URL, star_file)
    df, star_memory_mean = load(report_file, star_file, scaling_json)
    report_values(df, star_memory_mean)
    plt.rcParams.update({"font.size": 7, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": 0.8})
    fig = plt.figure(figsize=(7.0, 2.3))
    ax_rt = fig.add_axes([0.075, 0.17, 0.30, 0.71])
    ax_mem = fig.add_axes([0.455, 0.17, 0.30, 0.71])
    draw_panel(ax_rt, df, "Runtime", "Runtime (minutes)", "Runtime vs. number of reads", log_y=True)
    draw_panel(ax_mem, df, "Memory", "Peak memory (GB)", "Peak memory vs. number of reads",
               y_thresholds={"STAR alignment": star_memory_mean, "standard laptop": 16})
    ax_mem.set_ylim(-1, 38)

    for ax, letter in ((ax_rt, "a"), (ax_mem, "b")):
        fig.text(ax.get_position().x0 - 0.068, 0.99, letter, fontsize=15, family="Arial", va="top")

    handles = [Line2D([0], [0], marker=marker, color=color, lw=1.2, ms=4.5 if marker == "o" else 4.2, label=label)
               for label, color, marker in TOOLS.values()]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(0.77, 0.52), frameon=False, fontsize=7.5, handlelength=2.0, handletextpad=0.5, labelspacing=0.9)
    fig.savefig(out_file)
    print(f"wrote {out_file}")


if __name__ == "__main__":
    main(*sys.argv[1:5])
