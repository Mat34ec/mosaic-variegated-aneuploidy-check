"""Figure 1: the workflow.

    python figures/fig1.py fig1

Draws the overview schematic and writes fig1.png and fig1.pdf. No data needed.
"""
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

INK, GREY, SOFT, RULE = "#222222", "#555555", "#f4f4f4", "#cfcfcf"
BLUE, ORANGE, TAIL = "#1f5fa8", "#c8501e", "#ececec"
MM = 1 / 25.4

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "mathtext.default": "regular",
    "pdf.fonttype": 42, "svg.fonttype": "none",
})

out = sys.argv[1] if len(sys.argv) > 1 else "fig1"
W, H = 180, 84
fig = plt.figure(figsize=(W * MM, H * MM))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(0, H)
ax.axis("off")


def text(x, y, s, size=6.3, color=GREY, weight="normal", ha="left", va="baseline", **kw):
    ax.text(x, y, s, fontsize=size, color=color, fontweight=weight, ha=ha, va=va, **kw)


def arrow(x0, y0, x1, y1, color=INK):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=5.5,
                                 lw=0.6, color=color, shrinkA=0, shrinkB=0))


def step(x, y, title, lines):
    text(x, y, title, size=6.8, color=INK, weight="bold")
    for i, s in enumerate(lines):
        text(x, y - 4.0 - 3.2 * i, s)


def box(x, y, w, h, title, lines):
    ax.add_patch(Rectangle((x, y), w, h, facecolor=SOFT, edgecolor=INK, lw=0.6))
    text(x + 2.2, y + h - 4.2, title, size=6.8, color=INK, weight="bold")
    for i, s in enumerate(lines):
        text(x + 2.2, y + h - 8.0 - 3.1 * i, s)


def sketch(x, y, w, h, kind):
    """A small allele-balance density over the diploid reference (dotted)."""
    xs = np.linspace(0.15, 0.85, 200)
    sd = 0.055
    diploid = np.exp(-0.5 * ((xs - 0.5) / sd) ** 2)
    if kind == "gain":
        f = 0.3
        curve = (np.exp(-0.5 * ((xs - 1 / (2 + f)) / sd) ** 2)
                 + np.exp(-0.5 * ((xs - (1 + f) / (2 + f)) / sd) ** 2))
        colour = BLUE
    else:
        curve = np.exp(-0.5 * ((xs - 0.43) / (sd * 1.05)) ** 2)
        colour = ORANGE
    curve = curve / curve.sum() * diploid.sum()
    top = max(curve.max(), diploid.max())
    px = x + (xs - 0.15) / 0.7 * w
    for lo_, hi_ in ((0.15, 0.40), (0.60, 0.85)):
        ax.add_patch(Rectangle((x + (lo_ - 0.15) / 0.7 * w, y), (hi_ - lo_) / 0.7 * w, h,
                               facecolor=TAIL, edgecolor="none"))
    ax.plot(px, y + diploid / top * h * 0.95, color=GREY, lw=0.5, ls=(0, (1, 1)))
    ax.fill_between(px, y, y + curve / top * h * 0.95, color=colour, alpha=0.85, lw=0)
    ax.plot([x, x + w], [y, y], color=INK, lw=0.5)


# input
ax.add_patch(Rectangle((3, 34), 27, 22, facecolor="white", edgecolor=INK, lw=0.7))
text(16.5, 50.5, "One VCF", size=7.5, color=INK, weight="bold", ha="center")
for i, s in enumerate(["single sample", "GT, GQ and AD fields", "no parents or", "matched normal"]):
    text(16.5, 46.0 - 3.2 * i, s, ha="center")

# connectors from the input to both parts
ax.plot([30, 33.5], [45, 45], color=INK, lw=0.6)
ax.plot([33.5, 33.5], [30.6, 69.6], color=INK, lw=0.6)
arrow(33.5, 69.6, 38, 69.6)
arrow(33.5, 30.6, 38, 30.6)

# separator between the two parts
ax.plot([35, 178], [44.5, 44.5], color=RULE, lw=0.5)

# a: variants in twelve genes
text(35, 78.5, "a", size=8, color=INK, weight="bold")
text(39.5, 78.5, "Variants in twelve MVA genes", size=7, color=INK, weight="bold")
step(39.5, 68.5, "Gene panel", ["12 genes in 3 tiers", "coordinates from Ensembl", "±5 kb, dated record"])
arrow(68.5, 69.6, 72.5, 69.6)
step(74, 68.5, "Annotation", ["VEP consequence", "gnomAD frequency;", "absent counts as 0", "ClinVar status"])
arrow(100.5, 69.6, 104.5, 69.6)
step(106, 68.5, "Triage", ["rare damaging variants", "homozygous model", "compound heterozygous", "model, every pair"])
arrow(133, 62.5, 138, 62.5)
box(138.5, 63.5, 39.5, 12.5, "Ranked candidates", ["genes, variants and pairs"])
box(138.5, 48.0, 39.5, 14.0, "Set-aside list", ["every unranked variant, by reason;", "ClinVar pathogenic sites named"])

# b: copy number and LOH
text(35, 39.5, "b", size=8, color=INK, weight="bold")
text(39.5, 39.5, "Copy number and loss of heterozygosity", size=7, color=INK, weight="bold")
step(39.5, 29.5, "Summaries", ["per chromosome and", "per 10 Mb bin", "depth ratio,", "heterozygous fraction"])
arrow(68.5, 30.6, 72.5, 30.6)
step(74, 29.5, "Allele-balance tails", ["share of sites below", "0.40 and above 0.60", "hi/lo = high / low"])
arrow(100.5, 30.6, 104.5, 30.6)
text(106, 29.5, "Reading the tails", size=6.8, color=INK, weight="bold")
sketch(106, 17.5, 11.5, 7.0, "gain")
sketch(120.5, 17.5, 11.5, 7.0, "map")
text(111.75, 13.6, "both tails:", ha="center", size=5.8)
text(111.75, 10.8, "copy number", ha="center", size=5.8)
text(111.75, 8.0, "or LOH", ha="center", size=5.8)
text(126.25, 13.6, "low tail only:", ha="center", size=5.8)
text(126.25, 10.8, "mismapping", ha="center", size=5.8)
arrow(133, 23.5, 138, 23.5)
box(138.5, 24.5, 39.5, 12.5, "Per-chromosome table", ["depth, both tails, hi/lo, flag"])
box(138.5, 9.0, 39.5, 14.0, "LOH scan", ["E[z²] by sign of z,", "per 10 Mb bin"])

fig.savefig(out + ".png", dpi=600)
fig.savefig(out + ".pdf")
