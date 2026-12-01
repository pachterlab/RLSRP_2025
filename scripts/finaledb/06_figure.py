"""Figure: varseek screens every public FinaleDB cfDNA run against COSMIC on a GPU (scale + calibrated sensitivity).

(a) genotyping time versus reads processed per batch; (b) per-run sequencing depth and elapsed-time summary;
(c) per-gene scan of recurrent COSMIC driver hotspots for excess carrier runs within each cancer type; (d) detection rate vs
population allele frequency, observed and predicted from each sample's depth (held-out calibration).

usage: python 06_figure.py ROOT OUT_PREFIX
"""
import glob, json, re, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec, ticker

ROOT, OUTP = sys.argv[1], sys.argv[2]
A = f"{ROOT}/analysis"

plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7,
                     "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "svg.fonttype": "none"})
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"
GROUP_COL = {"Healthy": "#257de0", "Non-cancer disease": "#00b894", "Cancer": "#f47230"}   # categorical slots 1-3
BLUES = ["#9dc8f7", "#519ced", "#2370cd", "#0e3d7e"]                                       # sequential (depth)

samples = pd.read_csv(f"{A}/samples.tsv", sep="\t")
samples = samples[samples.screened]
calib = pd.read_csv(f"{A}/calibration.tsv", sep="\t")
summary = json.load(open(f"{A}/summary.json"))
timing = pd.read_csv(f"{ROOT}/results/timing.tsv", sep="\t")
bench = json.load(open(f"{ROOT}/warm_benchmark.json"))

fig = plt.figure(figsize=(7.2, 5.6))
gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.36, hspace=0.45, left=0.105, right=0.985, top=0.95, bottom=0.085)


def letter(ax, s, x=None, y=None):
    """Panel letter in figure coordinates, aligned above the plot."""
    bb = ax.get_position()
    fx = 0.008 if bb.x0 < 0.4 else 0.505
    fig.text(fx, bb.y1 + 0.012, s, fontsize=9, fontweight="bold", va="bottom", ha="left", color=TEXT)


def fmt_big(n):
    return f"{n / 1e9:.1f} B" if n >= 1e9 else f"{n / 1e6:.2f} M" if n >= 1e6 else f"{n:,.0f}"


# ---------------- (a) genotyping throughput ----------------
ax = fig.add_subplot(gs[0, 0])
tb = timing[timing.stage == "vk_count"].copy()
proc = {}
for f in glob.glob(f"{ROOT}/results/b*.run_info.txt"):
    b = int(re.search(r"/b(\d+)\.run_info", f).group(1))
    m = re.search(r'"n_processed":\s*(\d+)', open(f).read())
    if m:
        proc[b] = int(m.group(1))
tb["reads"] = tb.batch.astype(int).map(proc)
if tb.reads.isna().any() or len(tb) != len(proc):
    raise ValueError("Every timed vk count batch needs a matching processed-read count")
rate = tb.reads.sum() / tb.seconds.sum()
x = tb.reads / 1e9
y = tb.seconds / 60
xx = np.linspace(0, x.max() * 1.06, 100)
ax.plot(xx, xx * 1e9 / rate / 60, color="#85aee4", lw=1.2, label="Mean throughput")
ax.scatter(x, y, s=24, color="#2370cd", edgecolor="white", linewidth=0.6, zorder=3,
           label=f"{len(tb)} batches")
ax.set_xlim(0, x.max() * 1.1)
ax.set_ylim(0, max(y.max(), xx[-1] * 1e9 / rate / 60) * 1.13)
ax.set_xlabel("Mate reads processed per batch (billions)")
ax.set_ylabel("vk count wall time (min)")
ax.grid(True, color=GRID, lw=0.5); ax.set_axisbelow(True)
ax.legend(loc="upper left", frameon=False, handlelength=1.4, borderaxespad=0.3)
letter(ax, "a", x=-0.27)

# ---------------- (b) depth + throughput ----------------
ax = fig.add_subplot(gs[0, 1])
cov = samples.coverage_x.clip(lower=0.1)
edges = np.logspace(np.log10(0.8), np.log10(150), 19)
bottom = np.zeros(len(edges) - 1)
for g in ["Cancer", "Non-cancer disease", "Healthy"]:
    h, _ = np.histogram(cov[samples.group == g], edges)
    ax.bar(edges[:-1], h, width=np.diff(edges), bottom=bottom, align="edge", color=GROUP_COL[g],
           edgecolor="white", linewidth=0.8, label=f"{g} (n = {(samples.group == g).sum()})")
    bottom += h
ax.set_xscale("log")
ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:g}×"))
ax.set_xlabel("Sequencing depth (bases sequenced / genome size)")
ax.set_ylabel("Runs")
ax.legend(loc="upper left", frameon=False, handlelength=1, handleheight=0.8, borderaxespad=0.2, bbox_to_anchor=(0.2, 1.0))
ax.set_ylim(0, bottom.max() * 1.55)
ax.yaxis.set_major_locator(ticker.MaxNLocator(integer=True))
letter(ax, "b")

# ---------------- (c) driver-hotspot scan ----------------
ax = fig.add_subplot(gs[1, 0])
assoc = pd.read_parquet(f"{A}/association.parquet")
hcalls = pd.read_csv(f"{A}/hotspot_calls.tsv", sep="\t")
hs = summary["hotspot_scan"]
chroms = [str(i) for i in range(1, 23)] + ["X"]
d = assoc[assoc.chrom.isin(chroms)].copy()
clen = d.groupby("chrom").pos.max().reindex(chroms).fillna(1e6) * 1.02
off = clen.cumsum().shift(fill_value=0)
d["x"] = d.pos + d.chrom.map(off)
d["mlp"] = -np.log10(d.p.clip(lower=1e-300))
markers = {t: m for t, m in zip(sorted(d.tissue.unique()), ["o", "s", "^", "D"])}
for i, c in enumerate(chroms):
    if i % 2: ax.axvspan(off[c], off[c] + clen[c], color="#f4f4f4", lw=0, zorder=0)
for t, m in markers.items():
    dt = d[d.tissue == t]
    n = int(dt.n_tissue.iloc[0])
    ax.scatter(dt.x, dt.mlp, s=9, marker=m, facecolor="white", edgecolor="#8c8c8c", linewidth=0.6, zorder=2,
               label=f"{t} (n = {n})")
thr = -np.log10(0.05 / hs["tests"])
ax.axhline(thr, color=TEXT2, lw=0.6, ls="--", zorder=1)
hits = d[d.mlp >= thr]
for _, h in hits.iterrows():
    ax.scatter(h.x, h.mlp, s=22, marker=markers[h.tissue], color="#f47230", edgecolor="white", linewidth=0.5, zorder=4)
    hc = hcalls[(hcalls.gene == h.gene) & (hcalls.disease == h.tissue)]
    muts = ", ".join(f"{a.replace('p.', '')} ({smp})" for a, smp in zip(hc["Mutation AA"], hc["sample"]))
    ax.annotate(f"{h.gene}, {h.tissue.split()[0].lower()}: {int(h.O)}/{int(h.n_tissue)} runs "
                f"({h.E:.2f} expected)\n{muts}",
                (h.x, h.mlp), xytext=(-7, 0), textcoords="offset points", fontsize=5.5, color=TEXT, va="center", ha="right")
mids = off + clen / 2
ax.set_xticks([mids[c] for c in chroms])
ax.set_xticklabels([c if (i % 2 == 0 or c == "X") else "" for i, c in enumerate(chroms)], fontsize=5.5)
ax.tick_params(axis="x", length=0)
ax.set_xlim(0, (off + clen).iloc[-1]); ax.set_ylim(0, max(d.mlp.max(), thr) * 1.6)
ax.set_xlabel("Chromosome (CGC tier-1 genes)")
ax.set_ylabel("−log$_{10}$ P (excess carrier runs)")
ax.legend(loc="upper left", frameon=False, fontsize=5.5, handletextpad=0.2, borderaxespad=0.1)
letter(ax, "c")

# ---------------- (d) calibration ----------------
ax = fig.add_subplot(gs[1, 1])
s2 = samples.sort_values("coverage_x")
indiv = s2[~s2.pooled]
indiv = indiv[indiv.absent_rate < 2 * indiv.absent_rate.median()]          # typical error floor
targets = [indiv.coverage_x.min(), indiv.coverage_x.median(), 15, indiv.coverage_x.max()]
picks = [indiv.run_accession.iloc[int(np.argmin(np.abs(np.log(indiv.coverage_x.values / t))))] for t in targets]
picks = list(dict.fromkeys(picks))
lab_y = []
for col, r in zip(BLUES[-len(picks):] if len(picks) <= 4 else BLUES, picks):
    c = calib[calib.run_accession == r].sort_values("af_mean")
    srow = samples.set_index("run_accession").loc[r]
    ax.plot(c.af_mean, c.predicted_germline, color=col, lw=1.2)
    if pd.notna(srow.absent_rate) and srow.absent_rate > 0:
        ax.axhline(srow.absent_rate, color=col, lw=0.6, ls=":", alpha=0.9)
    held = ~c.fit_set
    ax.scatter(c.af_mean[held], c.observed[held], s=12, color=col, edgecolor="white", linewidth=0.5, zorder=3)
    ax.scatter(c.af_mean[~held], c.observed[~held], s=12, facecolor="white", edgecolor=col, linewidth=0.9, zorder=3)
    lab_y.append([c.predicted_germline.iloc[-1], f"{srow['sample']} ({srow.coverage_x:.0f}×)", c.af_mean.iloc[-1]])
lab_y.sort(key=lambda v: -v[0])
for i in range(1, len(lab_y)):
    lab_y[i][0] = min(lab_y[i][0], lab_y[i - 1][0] / 1.9)
for yv, txt, xv in lab_y:
    ax.text(xv * 1.2, yv, txt, va="center", fontsize=5.5, color=TEXT)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(1e-5, 12); ax.set_ylim(1e-6, 1.3)
ax.set_xlabel("Population allele frequency (gnomAD)")
ax.set_ylabel("Fraction of COSMIC variants detected")
ax.xaxis.set_major_locator(ticker.LogLocator(numticks=7))
ax.set_xticks([1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]); ax.set_xticklabels(["10$^{-5}$", "10$^{-4}$", "10$^{-3}$", "0.01", "0.1", "1"])
ax.set_yticks([1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]); ax.set_yticklabels(["10$^{-6}$", "10$^{-5}$", "10$^{-4}$", "10$^{-3}$", "0.01", "0.1", "1"])
from matplotlib.lines import Line2D
h = [Line2D([], [], color=TEXT2, lw=1.2, label="predicted from depth (germline)"),
     Line2D([], [], marker="o", ls="none", color=TEXT2, mec="white", ms=4, label="observed (held out)"),
     Line2D([], [], marker="o", ls="none", mfc="white", mec=TEXT2, ms=4, label="observed (fit, AF ≥ 0.95)"),
     Line2D([], [], color=TEXT2, lw=0.6, ls=":", label="rate at variants absent from gnomAD")]
ax.legend(handles=h, loc="upper left", frameon=False, fontsize=5.5, handlelength=1.6, borderaxespad=0.1)
cs = summary["calibration"]
# inset: observed vs predicted, all samples, held-out bins
ins = ax.inset_axes([0.64, 0.10, 0.33, 0.36])
t = calib[~calib.fit_set & (calib.n_variants >= 50) & (calib.af_lo >= 0.01)]
ins.scatter(t.predicted_germline, t.observed, s=2.5, c=np.log10(t.coverage_x), cmap=matplotlib.colors.LinearSegmentedColormap.from_list("b", BLUES),
            linewidths=0, rasterized=True)
lim = [0, max(t.predicted_germline.max(), t.observed.max()) * 1.05]
ins.plot(lim, lim, color=TEXT2, lw=0.5, ls="--"); ins.set_xlim(lim); ins.set_ylim(lim)
ins.set_xlabel("Predicted", fontsize=5.5, labelpad=1); ins.set_ylabel("Observed", fontsize=5.5, labelpad=1)
ins.tick_params(labelsize=5, length=2, pad=1)
ins.text(0.04, 0.96, f"r = {cs['pearson_r']:.3f}\n{len(samples)} runs × AF bins", transform=ins.transAxes, va="top", fontsize=5, color=TEXT)
for s in ins.spines.values(): s.set_linewidth(0.5)
letter(ax, "d")

fig.savefig(OUTP + ".pdf"); fig.savefig(OUTP + ".png", dpi=300)
print("saved", OUTP + ".pdf")
