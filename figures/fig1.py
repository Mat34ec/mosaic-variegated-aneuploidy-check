"""Figure 1: method overview (schematic). Usage: python fig1.py OUTPREFIX"""
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon

out = sys.argv[1]
INK = "#1f2328"; MUTED = "#6e7781"; BAR = "#3b6fb6"; TAIL = "#e8eef7"
WARM = "#b5532a"; LINE = "#8c959f"; FILL = "#f6f8fa"
plt.rcParams.update({"font.family": "DejaVu Sans"})

W, H = 152, 89                       # 1 unit = 0.05 in on both axes
fig = plt.figure(figsize=(W * 0.05, H * 0.05))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
fig.canvas.draw(); R = fig.canvas.get_renderer()

def wu(s, fs, weight="normal", family="DejaVu Sans"):
    t = ax.text(0, 0, s, fontsize=fs, fontweight=weight, family=family)
    w = t.get_window_extent(renderer=R).width / fig.dpi / 0.05; t.remove(); return w

def fit(lines, maxw, fs=7.2):
    while fs > 5.5 and not all(wu(l, fs, "bold" if i == 0 else "normal") <= maxw for i, l in enumerate(lines)):
        fs -= 0.1
    return fs

# ---- layout ---------------------------------------------------------------
ya = 65.5; yb0, yb1 = 18, 35; yb = (yb0 + yb1) / 2
B = {
  "vcf":  dict(x=(2, 23),   y=(39, 55), lines=["One VCF", "single sample", "no matched normal", "fields GT, GQ, AD"], face=FILL),
  "A":    dict(x=(30, 67),  y=(56.5, 74.5), lines=["Per chromosome and bin", "depth ratio to genome median",
                                             "heterozygous fraction", "tails P(AB < 0.40), P(AB > 0.60)"]),
  "gain": dict(x=(97, 150), y=(67.5, 83.5), lines=["Both tails, hi/lo ≈ 1", "a real change: gain or loss",
                                             "if depth moves with it, LOH if not.", "E[z²] up on both signs confirms"],
               edge=BAR, lw=1.3, tx=113.5, align="left"),
  "mism": dict(x=(97, 150), y=(47.5, 63.5), lines=["Low tail only, hi/lo ≪ 1", "paralogous mismapping, whatever",
                                             "depth says. Reads from a", "paralogue carry the reference base"],
               edge=WARM, lw=1.3, tx=113.5, align="left"),
  "p1":   dict(x=(30, 55),  y=(yb0, yb1), lines=["12-gene panel", "fetched live from", "Ensembl, provenance", "logged on every run"]),
  "p2":   dict(x=(60, 93),  y=(yb0, yb1), lines=["VEP annotation", "frequency from gnomAD only,", "never from INFO/AF;", "absent from gnomAD = 0"]),
  "p3":   dict(x=(98, 123), y=(yb0, yb1), lines=["Triage", "both recessive models,", "pairs emitted, every", "set-aside counted"]),
  "p4":   dict(x=(128, 150), y=(yb0, yb1), lines=["Seven checks", "sharing no", "assumptions", "with triage (Table 3)"]),
}
def maxw(b):
    return (b["x"][1] - b["tx"]) - 2.6 if b.get("align") == "left" else (b["x"][1] - b["x"][0]) - 2.6
BODY = min(fit(b["lines"], maxw(b)) for b in B.values())

def draw_box(b):
    (x0, x1), (y0, y1) = b["x"], b["y"]
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0,rounding_size=1.5",
                 linewidth=b.get("lw", 0.9), edgecolor=b.get("edge", LINE), facecolor=b.get("face", "white"), zorder=2))
    align = b.get("align", "center"); lh = BODY * 0.48
    cx = (x0 + x1) / 2 if align == "center" else b["tx"]
    ytop = (y0 + y1) / 2 + (len(b["lines"]) - 1) * lh / 2
    for i, t in enumerate(b["lines"]):
        ax.text(cx, ytop - i * lh, t, ha=align, va="center", fontsize=BODY, color=INK,
                fontweight="bold" if i == 0 else "normal", zorder=3)

def arrow(x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), zorder=1,
                arrowprops=dict(arrowstyle="-|>", color=LINE, lw=0.9, shrinkA=0, shrinkB=0, mutation_scale=8))
def poly(pts):
    xs, ys = zip(*pts); ax.plot(xs, ys, color=LINE, lw=0.9, zorder=1)
def title(x, y, letter, text):
    ax.text(x, y, letter, fontsize=9.5, fontweight="bold", color=INK, va="center")
    ax.text(x + 3.6, y, text, fontsize=8.2, fontweight="bold", color=INK, va="center")

for b in B.values():
    draw_box(b)

# ---- lane a ---------------------------------------------------------------
title(30, 85.5, "a", "Copy-number lane: allele-balance symmetry test")
ax.text(48.5, 52.2, "Positive control: any single-copy\nchromosome, depth ratio 0.50", ha="center", va="center",
        fontsize=BODY - 0.3, color=MUTED, linespacing=1.25)
dx0, dcx, dx1, dh = 72, 81, 90, 9
ax.add_patch(Polygon([[dx0, ya], [dcx, ya + dh], [dx1, ya], [dcx, ya - dh]], closed=True,
                     facecolor="white", edgecolor=LINE, lw=0.9, zorder=2))
ax.text(dcx, ya, "Which\ntails rise?", ha="center", va="center", fontsize=BODY + 0.4, color=INK,
        fontweight="bold", zorder=3, linespacing=1.15)
poly([(23, 51), (26.5, 51), (26.5, ya)]); arrow(26.5, ya, 30, ya)
arrow(67, ya, dx0, ya)
gy = sum(B["gain"]["y"]) / 2; my = sum(B["mism"]["y"]) / 2
poly([(dx1, ya), (93.5, ya), (93.5, gy)]); arrow(93.5, gy, 97, gy)
poly([(93.5, ya), (93.5, my)]); arrow(93.5, my, 97, my)

# schematic allele-balance densities, area-normalised on one shared scale
x = np.linspace(0.15, 0.85, 600); step = x[1] - x[0]
def g(m, s): return np.exp(-0.5 * ((x - m) / s) ** 2)
raw = {"base": g(0.5, 0.05),
       "gain": 0.5 * g(1 / 2.3, 0.05) + 0.5 * g(1.3 / 2.3, 0.05),    # f = 0.30 trisomy modes
       "mism": 0.64 * g(0.5, 0.05) + 0.36 * g(0.39, 0.05)}           # reference-only excess
dens = {k: v / (v.sum() * step) for k, v in raw.items()}
sc = 0.92 / dens["base"].max()
for key, col in (("gain", BAR), ("mism", WARM)):
    (x0, x1), (y0, y1) = B[key]["x"], B[key]["y"]
    ia = fig.add_axes([(x0 + 1.8) / W, (y0 + 2.0) / H, 13.6 / W, (y1 - y0 - 4.0) / H])
    ia.axvspan(0.15, 0.40, color=TAIL, lw=0); ia.axvspan(0.60, 0.85, color=TAIL, lw=0)
    ia.fill_between(x, 0, dens[key] * sc, color=col, alpha=0.88, lw=0)
    ia.plot(x, dens["base"] * sc, color=INK, lw=0.7, ls=(0, (1.6, 1.4)))
    ia.set_xlim(0.15, 0.85); ia.set_ylim(0, 1.04); ia.set_xticks([]); ia.set_yticks([])
    for s in ("top", "right", "left"): ia.spines[s].set_visible(False)
    ia.spines["bottom"].set_color(MUTED); ia.spines["bottom"].set_linewidth(0.6); ia.patch.set_alpha(0)

# ---- lane b ---------------------------------------------------------------
title(30, 41, "b", "Variant lane: a narrow panel, examined exhaustively")
poly([(23, 43), (26.5, 43), (26.5, yb)]); arrow(26.5, yb, 30, yb)
chain = ["p1", "p2", "p3", "p4"]
for a, b in zip(chain[:-1], chain[1:]):
    arrow(B[a]["x"][1], yb, B[b]["x"][0], yb)

# ---- check strip ----------------------------------------------------------
ax.add_patch(FancyBboxPatch((2, 2), 148, 13, boxstyle="round,pad=0,rounding_size=1.5", linewidth=0, facecolor=TAIL, zorder=1))
rows = [
    [("Check lane a without patient data:  ", "bold", "DejaVu Sans"),
     ("python validate.py", "normal", "DejaVu Sans Mono"),
     ("  →  synthetic VCF with known truth  →  7 assertions, about 0.5 s", "normal", "DejaVu Sans")],
    [("Check lane b without patient data:  ", "bold", "DejaVu Sans"),
     ("python benchmarks/filter_check.py", "normal", "DejaVu Sans Mono"),
     ("  →  128 public ClinVar pathogenic alleles  →  2,717 genotypes, about 10 s", "normal", "DejaVu Sans")],
]
fs_s = 7.4
while max(sum(wu(t, fs_s, w, f) for t, w, f in parts) for parts in rows) > 142 and fs_s > 5.5:
    fs_s -= 0.1
for yrow, parts in zip((10.9, 6.1), rows):
    xc = 5
    for t, w, f in parts:
        ax.text(xc, yrow, t, fontsize=fs_s, fontweight=w, family=f, color=INK, va="center"); xc += wu(t, fs_s, w, f)

fig.savefig(out + ".png", dpi=300); fig.savefig(out + ".pdf")
print("body font", round(BODY, 1), "strip font", round(fs_s, 1))
