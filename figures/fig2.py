"""Figure 2: allele balance separates a mosaic gain from mismapping.

    python figures/fig2.py tests/synthetic.vcf.gz fig2      # run validate.py first

Reads the synthetic benchmark VCF and writes fig2.png and fig2.pdf.
"""
import sys

import matplotlib
import numpy as np
import pysam

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

INK, GREY, LIGHT = "#222222", "#8a8a8a", "#d4d4d4"
BLUE, ORANGE, TAIL = "#1f5fa8", "#c8501e", "#f1f1f1"
MM = 1 / 25.4

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})

vcf, out = sys.argv[1], sys.argv[2]
CONTIGS = ["chrNORM", "chrGAIN", "chrMAP", "chrLOSS"]
data = {}
for c in CONTIGS:
    ab, dp = [], []
    for r in pysam.VariantFile(vcf).fetch(c):
        s = r.samples[0]
        a = s["AD"]
        d = sum(a)
        dp.append(d)
        if len(set(s["GT"])) > 1:
            ab.append(a[1] / d)
    data[c] = (np.array(ab), float(np.median(dp)))
base = data["chrNORM"][1]


def tails(c):
    ab = data[c][0]
    return (ab < 0.40).mean(), (ab > 0.60).mean()


fig = plt.figure(figsize=(180 * MM, 56 * MM))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.05], wspace=0.42,
                      left=0.065, right=0.985, bottom=0.2, top=0.86)
bins = np.arange(0.15, 0.8501, 0.025)


def hist_panel(ax, contig, colour, label):
    ax.axvspan(0.15, 0.40, color=TAIL, zorder=0, lw=0)
    ax.axvspan(0.60, 0.85, color=TAIL, zorder=0, lw=0)
    ref = data["chrNORM"][0]
    ax.hist(ref, bins=bins, weights=np.ones_like(ref) / len(ref),
            color=LIGHT, edgecolor="none", zorder=1)
    ab = data[contig][0]
    ax.hist(ab, bins=bins, weights=np.ones_like(ab) / len(ab),
            histtype="step", color=colour, lw=1.1, zorder=2)
    ax.set_xlim(0.15, 0.85)
    ax.set_ylim(0, 0.17)
    ax.set_xticks([0.2, 0.4, 0.5, 0.6, 0.8])
    ax.set_xticklabels(["0.2", "0.4", "0.5", "0.6", "0.8"])
    ax.set_yticks([0, 0.05, 0.10, 0.15])
    ax.set_xlabel("Allele balance")
    lo_n, hi_n = tails("chrNORM")
    lo, hi = tails(contig)
    for x, v, vn, ha in ((0.165, lo, lo_n, "left"), (0.835, hi, hi_n, "right")):
        ax.text(x, 0.158, f"{v:.3f}", color=colour, ha=ha, va="top", fontsize=6.5)
        ax.text(x, 0.143, f"{vn:.3f}", color=GREY, ha=ha, va="top", fontsize=6.5)
    ax.text(0.5, 0.176, label, color=colour, ha="center", va="bottom", fontsize=7)


ax_a = fig.add_subplot(gs[0, 0])
hist_panel(ax_a, "chrGAIN", BLUE, "Mosaic trisomy, f = 0.30")
ax_a.set_ylabel("Share of heterozygous sites")
ax_b = fig.add_subplot(gs[0, 1], sharey=ax_a)
hist_panel(ax_b, "chrMAP", ORANGE, "Paralogous mismapping")

ax_c = fig.add_subplot(gs[0, 2])
style = {"chrNORM": (GREY, "Diploid"), "chrGAIN": (BLUE, "Mosaic trisomy"),
         "chrMAP": (ORANGE, "Mismapping"), "chrLOSS": (INK, "Mosaic monosomy")}
ax_c.axhline(1.0, color=GREY, lw=0.6, ls=(0, (3, 2)), zorder=0)
xg = data["chrGAIN"][1] / base
ax_c.plot([xg, xg], [0.12, 0.86], color=LIGHT, lw=0.8, zorder=0)
ax_c.text(xg - 0.015, 0.49, "same depth", color=GREY, fontsize=6, rotation=90,
          ha="right", va="center")
offsets = {"chrNORM": (-0.025, 0.03, "right", "bottom"),
           "chrGAIN": (0.035, -0.03, "left", "top"),
           "chrMAP": (0.035, 0.0, "left", "bottom"),
           "chrLOSS": (0.0, -0.07, "center", "top")}
for c in CONTIGS:
    lo, hi = tails(c)
    x, y = data[c][1] / base, hi / lo
    col, name = style[c]
    ax_c.scatter([x], [y], s=16, color=col, zorder=3, edgecolor="white", linewidth=0.4,
                 clip_on=False)
    dx, dy, ha, va = offsets[c]
    ax_c.text(x + dx, y + dy, f"{name}\n{x:.3f}, {y:.2f}", color=col, fontsize=6,
              ha=ha, va=va, linespacing=1.15)
ax_c.set_xlim(0.4, 1.5)
ax_c.set_ylim(0, 1.3)
ax_c.set_xticks([0.5, 0.75, 1.0, 1.25])
ax_c.set_yticks([0, 0.5, 1.0])
ax_c.set_xlabel("Depth ratio")
ax_c.set_ylabel("Tail ratio, hi/lo")

for ax, letter in ((ax_a, "a"), (ax_b, "b"), (ax_c, "c")):
    ax.text(-0.2 if ax is not ax_b else -0.12, 1.13, letter, transform=ax.transAxes,
            fontsize=8, fontweight="bold", va="bottom", ha="left", color=INK)

fig.savefig(out + ".png", dpi=600)
fig.savefig(out + ".pdf")
