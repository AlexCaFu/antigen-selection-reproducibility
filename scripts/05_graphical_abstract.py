import json, os, sys
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
RES, FIG = sys.argv[1], sys.argv[2]
d = json.load(open(os.path.join(RES, "02_analysis.json")))
plt.rcParams.update({"font.family":"DejaVu Sans"})
NAVY,TEAL,AMBER,RUST,GREY,INK="#1f3a5f","#2a9d8f","#e9c46a","#c1534a","#9aa0a8","#14202e"

fig=plt.figure(figsize=(7.4,4.3)); fig.patch.set_facecolor("white")
ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis("off")
ax.text(50,95,"Conservation-based antigen ranking in measles H and F is not reproducible",
        ha="center",va="center",fontsize=10,fontweight="bold",color=INK)
BX=[4,38,72]; BW=24; BY=23; BH=60
def box(i,ec):
    ax.add_patch(FancyBboxPatch((BX[i],BY),BW,BH,boxstyle="round,pad=0.9,rounding_size=1.8",
        fc="#f3f6f9",ec=ec,lw=1.2,mutation_aspect=0.42))
def cx(i): return BX[i]+BW/2
def arrow(x0,x1,y=53):
    ax.add_patch(FancyArrowPatch((x0,y),(x1,y),arrowstyle="-|>",mutation_scale=12,lw=1.4,color=GREY))

box(0,NAVY); X=cx(0)
ax.text(X,78.5,"T H E   S E T T I N G",ha="center",fontsize=6.3,color=NAVY,fontweight="bold")
ax.text(X,70.0,"58,213",ha="center",va="center",fontsize=18,fontweight="bold",color=NAVY)
ax.text(X,63.0,"measles cases in the Americas\nto 13 Nov 2026, with 82 deaths",
        ha="center",va="center",fontsize=6.1,color=INK,linespacing=1.6)
ax.plot([X-8,X+8],[57.5,57.5],color="#d4dae1",lw=1)
ax.text(X,49.5,"Bolivia, Mexico and the\nUnited States lose measles\nelimination status",
        ha="center",va="center",fontsize=6.9,color=INK,linespacing=1.75)
ax.text(X,33.0,"A coverage failure,\nnot a vaccine failure",ha="center",va="center",
        fontsize=7.6,color=RUST,fontweight="bold",linespacing=1.7)
arrow(30.5,36.5)

box(1,TEAL); X=cx(1)
ax.text(X,78.5,"W H A T   W E   D I D",ha="center",fontsize=6.3,color=TEAL,fontweight="bold")
ax.text(X,70.0,"7,251",ha="center",va="center",fontsize=18,fontweight="bold",color=TEAL)
ax.text(X,63.0,"curated glycoprotein sequences\nfrom NCBI, 188 and 135 countries",
        ha="center",va="center",fontsize=6.1,color=INK,linespacing=1.6)
ent=np.genfromtxt(os.path.join(RES,"entropy_H.csv"),delimiter=",",names=True)
axi=fig.add_axes([0.405,0.515,0.215,0.066]); axi.axis("off")
axi.fill_between(ent["position"],0,ent["shannon_entropy_bits"],color=NAVY,lw=0); axi.set_ylim(0,1.35)
ax.text(X,46.0,"H  n = 4,185      F  n = 3,066\ngenotypes D8, B3, H1, D4",
        ha="center",va="center",fontsize=6.3,color=INK,linespacing=1.7)
ax.text(X,33.0,"Every 9- and 15-mer window\nranked by conservation",ha="center",va="center",
        fontsize=7.0,color=TEAL,fontweight="bold",linespacing=1.7)
arrow(64.5,70.5)

box(2,RUST); X=cx(2)
ax.text(X,78.5,"W H A T   W E   F O U N D",ha="center",fontsize=6.3,color=RUST,fontweight="bold")
axf=fig.add_axes([0.760,0.585,0.180,0.145])
labs=[];vals=[];los=[];his=[];cols=[]
for prot,col in (("H",NAVY),("F",TEAL)):
    for w in (9,15):
        k=d[prot]["window_%d"%w]; labs.append("%s %d"%(prot,w))
        vals.append(k["tier_jaccard_bootstrap_mean"])
        los.append(k["tier_jaccard_bootstrap_ci95"][0]); his.append(k["tier_jaccard_bootstrap_ci95"][1])
        cols.append(col)
y=np.arange(len(labs))[::-1]
for i in range(len(labs)):
    axf.plot([los[i],his[i]],[y[i],y[i]],color=GREY,lw=1.8,solid_capstyle="round")
    axf.plot(vals[i],y[i],"o",color=cols[i],ms=3.2,zorder=3)
axf.set_xlim(0,1.02); axf.set_ylim(-0.5,len(labs)-0.5)
axf.set_yticks(y); axf.set_yticklabels(labs,fontsize=5.0)
axf.set_xticks([0,0.5,1.0]); axf.tick_params(labelsize=5.0,pad=1,length=2)
for s in ("top","right"): axf.spines[s].set_visible(False)
axf.spines["bottom"].set_linewidth(0.6); axf.spines["left"].set_linewidth(0.6)
axf.axvline(1.0,color=GREY,ls=":",lw=.7)
axf.set_xlabel("tier Jaccard under resampling",fontsize=5.3,labelpad=1.5,color=INK)
ax.text(X,45.5,"A third to a half of the\ncandidate tier is lost on\nan equally valid resample",
        ha="center",va="center",fontsize=6.4,color=INK,linespacing=1.7)
ax.text(X,32.0,"Report evidence tiers with\nuncertainty, not one\ntop candidate",ha="center",va="center",
        fontsize=7.3,color=RUST,fontweight="bold",linespacing=1.7)

ax.text(50,16.0,"Ranking within a single circulating genotype retains 5% to 34% of the pooled tier. At n = 100 sequences, 9% to 28%.",
        ha="center",fontsize=6.7,color=INK)
ax.text(50,10.5,"Sequence provenance, analysis code, an adversarial defect register and every result file are deposited.",
        ha="center",fontsize=6.2,color=GREY,style="italic")
ax.plot([26,74],[5.8,5.8],color="#e2e6ea",lw=1)
ax.text(50,2.2,"Cabrera-Fuentes et al.    PharmaVac    measles H and F antigen prioritization",
        ha="center",fontsize=5.9,color=GREY)
fig.savefig(os.path.join(FIG,"Graphical_Abstract.png"),dpi=400,facecolor="white",bbox_inches="tight")
fig.savefig(os.path.join(FIG,"Graphical_Abstract.pdf"),facecolor="white",bbox_inches="tight")
print("ok")
