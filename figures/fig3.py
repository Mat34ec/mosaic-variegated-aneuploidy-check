"""Figure 3: what common filtering steps lose, on public ClinVar alleles.

    python benchmarks/filter_check.py       # writes results/filter_check.txt
    python figures/fig3.py fig3

Reads benchmarks/clinvar_panel_alleles.tsv and results/filter_check.txt and
writes fig3.png and fig3.pdf. No patient data.
"""
import csv
import os
import random
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
INK, GREY, LIGHT = "#222222", "#8a8a8a", "#bdbdbd"
BLUE, ORANGE, DARK = "#1f5fa8", "#c8501e", "#4d4d4d"
MM = 1 / 25.4

# italic gene names are drawn with mathtext, so it must use the same font as the text
_installed = {f.name for f in font_manager.fontManager.ttflist}
SANS = next((f for f in ["Arial", "Liberation Sans", "Helvetica"] if f in _installed), "DejaVu Sans")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": [SANS, "DejaVu Sans"],
    "mathtext.default": "regular", "mathtext.fontset": "custom",
    "mathtext.rm": SANS, "mathtext.it": f"{SANS}:italic", "mathtext.cal": SANS,
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.minor.width": 0.4, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.minor.size": 1.5,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})

out = sys.argv[1] if len(sys.argv) > 1 else "fig3"

# ---- alleles: Tier 1 genes, highest gnomAD population frequency --------------
rows = [r for r in csv.DictReader(open(os.path.join(ROOT, "benchmarks", "clinvar_panel_alleles.tsv")),
                                  delimiter="\t")
        if r["in_gene"] == "True" and r["tier"] == "T1"]
genes = sorted({r["gene"] for r in rows}, key=lambda g: (-sum(r["gene"] == g for r in rows), g))
assert len(rows) == 65, len(rows)

# ---- genotypes kept per recipe, Tier 1, from the filter check report ---------
report = open(os.path.join(ROOT, "results", "filter_check.txt")).read()
block = report.split("GENOTYPES, Tier 1 genes:")[1].split("GENOTYPES, All 12 genes:")[0]
n_hom, n_het = map(int, re.search(r"(\d+) homozygous, (\d+) compound", block).groups())
LABELS = [
    ("Panel lane as released", "Workflow as released"),
    ("Frequency filter as exclusion rule", "Drop AF ≥ 0.01"),
    ("Frequency filter as inclusion rule", "Keep AF < 0.01"),
    ("Frequency filter on INFO/AF", "Keep INFO/AF < 0.01"),
    ("Loss-of-function consequences only", "Loss-of-function only"),
    ("Homozygous genotypes only", "Homozygous model only"),
]
kept = []
for key, label in LABELS:
    m = re.search(re.escape(key) + r".*?(\d+) \(\s*\d+%\)\s+(\d+) \(\s*\d+%\)", block)
    kept.append((label, int(m.group(1)), int(m.group(2))))

fig = plt.figure(figsize=(180 * MM, 64 * MM))
gs = fig.add_gridspec(1, 3, width_ratios=[0.13, 1.0, 1.05], wspace=0.06,
                      left=0.105, right=0.985, bottom=0.2, top=0.85)
ax0 = fig.add_subplot(gs[0, 0])
ax1 = fig.add_subplot(gs[0, 1], sharey=ax0)

rng = random.Random(7)
ypos = {g: len(genes) - 1 - i for i, g in enumerate(genes)}
for r in rows:
    y = ypos[r["gene"]] + rng.uniform(-0.28, 0.28)
    if r["absent"] == "True":
        ax0.scatter(rng.uniform(-0.3, 0.3), y, s=9, color=ORANGE, lw=0, zorder=3)
    else:
        ax1.scatter(float(r["af"]), y, s=9, color=DARK, lw=0, zorder=3)

ax0.set_xlim(-0.6, 0.6)
ax0.set_xticks([0])
ax0.set_xticklabels(["none"])
ax0.set_yticks([ypos[g] for g in genes])
ax0.set_yticklabels([rf"$\it{{{g}}}$  {sum(r['gene'] == g for r in rows)}" for g in genes])
ax0.set_ylim(-0.6, len(genes) - 0.4)
ax0.set_title("No gnomAD\nfrequency", fontsize=6.5, color=ORANGE, pad=3)

ax1.set_xscale("log")
ax1.set_xlim(3e-7, 4e-2)
ax1.set_xticks([1e-6, 1e-5, 1e-4, 1e-3, 1e-2])
ax1.spines["left"].set_visible(False)
ax1.tick_params(axis="y", left=False, labelleft=False)
for x, lab in ((0.005, "0.5%\ncut-off"), (0.01, "1%\nfilter")):
    ax1.axvline(x, color=GREY, lw=0.6, ls=(0, (3, 2)), zorder=1)
ax1.text(0.005, len(genes) - 0.45, "0.5%", color=GREY, fontsize=6, ha="right", va="bottom")
ax1.text(0.0105, len(genes) - 0.45, "1%", color=GREY, fontsize=6, ha="left", va="bottom")
ax1.set_xlabel("Highest gnomAD population frequency")
ax2 = fig.add_subplot(gs[0, 2])
gs.update(wspace=0.06)
pos = ax2.get_position()
ax2.set_position([pos.x0 + 0.13, pos.y0, pos.width - 0.13, pos.height])
y = list(range(len(kept)))[::-1]
h = 0.36
for yy, (label, hom, het) in zip(y, kept):
    ph, pc = 100 * hom / n_hom, 100 * het / n_het
    ax2.barh(yy + h / 2, ph, height=h, color=LIGHT, lw=0)
    ax2.barh(yy - h / 2, pc, height=h, color=BLUE, lw=0)
    ax2.text(ph + 1.5, yy + h / 2, f"{ph:.0f}", va="center", fontsize=6, color=INK)
    ax2.text(pc + 1.5, yy - h / 2, f"{pc:.0f}", va="center", fontsize=6, color=BLUE)
ax2.set_yticks(y)
ax2.set_yticklabels([k[0] for k in kept])
ax2.tick_params(axis="y", length=0)
ax2.set_xlim(0, 112)
ax2.set_xticks([0, 25, 50, 75, 100])
ax2.set_ylim(-0.6, len(kept) - 0.4)
ax2.set_xlabel("Genotypes still reported (%)")
ax2.legend(handles=[Patch(color=LIGHT, label=f"Homozygous (n = {n_hom})"),
                    Patch(color=BLUE, label=f"Compound heterozygous (n = {n_het})")],
           loc="center left", bbox_to_anchor=(0.1, 0.42), ncol=1, frameon=False,
           fontsize=6.5, handlelength=1.0, handleheight=0.8, columnspacing=1.2,
           borderaxespad=0.2)

fig.text(0.008, 0.93, "a", fontsize=8, fontweight="bold", color=INK)
fig.text(ax2.get_position().x0 - 0.135, 0.93, "b", fontsize=8, fontweight="bold", color=INK)

fig.savefig(out + ".png", dpi=600)
fig.savefig(out + ".pdf")
