import sys, pysam, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
vcf, out = sys.argv[1], sys.argv[2]
names = {"chrNORM":"Clean diploid","chrHEMI":"Hemizygous","chrGAIN":"Mosaic gain, f = 0.30","chrMAP":"Paralogous mismapping"}
data = {}
for c in names:
    ab=[]; dp=[]
    for r in pysam.VariantFile(vcf).fetch(c):
        s=r.samples[0]; a=s["AD"]; d=sum(a); dp.append(d)
        if len(set(s["GT"]))>1: ab.append(a[1]/d)
    data[c]=(np.array(ab), np.median(dp))
base=data["chrNORM"][1]
INK="#1f2328"; MUTED="#6e7781"; BAR="#3b6fb6"; TAIL="#e8eef7"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.edgecolor":MUTED,"axes.labelcolor":INK,"xtick.color":MUTED,"ytick.color":MUTED})
fig = plt.figure(figsize=(7.6,5.0))
gs = fig.add_gridspec(2,3,width_ratios=[1,1,0.85],wspace=0.45,hspace=0.55)
bins=np.linspace(0,1,41)
for i,c in enumerate(names):
    ax=fig.add_subplot(gs[i//2,i%2]); ab,d=data[c]
    ax.axvspan(0,0.40,color=TAIL,zorder=0); ax.axvspan(0.60,1,color=TAIL,zorder=0)
    w=np.ones_like(ab)/len(ab)
    ax.hist(ab,bins=bins,weights=w,color=BAR,edgecolor="white",linewidth=0.6)
    lo=(ab<0.40).mean(); hi=(ab>0.60).mean()
    ax.set_title(f"{names[c]}\ndepth ratio {d/base:.3f} · hi/lo {hi/lo:.2f}",fontsize=8.5,color=INK,loc="left")
    ax.set_xlim(0.15,0.85); ax.set_ylim(0,0.27)
    for s in ("top","right"): ax.spines[s].set_visible(False)
    if i%2==0: ax.set_ylabel("Fraction of het sites")
    if i//2==1: ax.set_xlabel("Allele balance")
ax=fig.add_subplot(gs[:,2])
order=list(names); vals=[]
for c in order:
    ab=data[c][0]; vals.append((ab>0.60).mean()/(ab<0.40).mean())
y=np.arange(len(order))[::-1]
ax.barh(y,vals,color=BAR,height=0.45)
ax.axvline(1,color=MUTED,lw=0.8,ls="--")
ax.set_yticks([])
for yy,v,c in zip(y,vals,order):
    ax.text(0,yy+0.38,names[c],fontsize=8,color=INK,va="bottom")
    ax.text(v+0.03,yy,f"{v:.2f}",va="center",fontsize=8,color=INK)
ax.spines["left"].set_color(MUTED)
ax.set_xlim(0,1.35); ax.set_ylim(-0.5,3.95); ax.set_xlabel("hi/lo tail ratio")
ax.set_title("Symmetry statistic\nP(AB>0.60) / P(AB<0.40)",fontsize=8.5,color=INK,loc="left",pad=10)
for s in ("top","right"): ax.spines[s].set_visible(False)
fig.text(0.01,0.005,"Synthetic data (tests/make_synthetic_vcf.py, seed 20261024), 4,000 sites per contig. Shaded: tails outside 0.40–0.60. Bottom row: identical depth lift.",fontsize=7,color=MUTED)
fig.savefig(out+".png",dpi=300,bbox_inches="tight"); fig.savefig(out+".pdf",bbox_inches="tight")
