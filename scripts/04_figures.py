import json, os, sys, csv
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
RES, FIG = sys.argv[1], sys.argv[2]; os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":0.8,
                     "axes.spines.top":False,"axes.spines.right":False})
d=json.load(open(os.path.join(RES,"02_analysis.json")))
NAVY,TEAL,AMBER,RUST,GREY="#1f3a5f","#2a9d8f","#e9c46a","#c1534a","#8a8f98"
ent={p:np.genfromtxt(os.path.join(RES,"entropy_%s.csv"%p),delimiter=",",names=True) for p in ("H","F")}
fig=plt.figure(figsize=(7.2,7.3)); gs=GridSpec(3,2,figure=fig,hspace=0.80,wspace=0.42)

ax=fig.add_subplot(gs[0,:])
ax.fill_between(ent["H"]["position"],0,ent["H"]["shannon_entropy_bits"],color=NAVY,lw=0,alpha=.85,label="H (n=4,185)")
ax.fill_between(ent["F"]["position"],0,-ent["F"]["shannon_entropy_bits"],color=TEAL,lw=0,alpha=.85,label="F (n=3,066)")
ax.axhline(0,color="k",lw=.6); ax.set_xlabel("Residue position"); ax.set_ylabel("Shannon entropy (bits)")
ax.set_yticks([-1,0,1]); ax.set_yticklabels(["1 (F)","0","1 (H)"],fontsize=7)
ax.legend(frameon=False,fontsize=7,loc="upper right",ncol=2)
ax.set_title("a   Per-position variability of H and F",loc="left",fontsize=8.5,fontweight="bold")

ax=fig.add_subplot(gs[1,0])
labs,vals,los,his,cols=[],[],[],[],[]
for prot,col in (("H",NAVY),("F",TEAL)):
    for w in (9,15):
        k=d[prot]["window_%d"%w]; labs.append("%s %d-mer"%(prot,w))
        vals.append(k["tier_jaccard_bootstrap_mean"]); los.append(k["tier_jaccard_bootstrap_ci95"][0])
        his.append(k["tier_jaccard_bootstrap_ci95"][1]); cols.append(col)
y=np.arange(len(labs))[::-1]
for i in range(len(labs)):
    ax.plot([los[i],his[i]],[y[i],y[i]],color=GREY,lw=1.8,solid_capstyle="round")
    ax.plot(vals[i],y[i],"o",color=cols[i],ms=4,zorder=3)
ax.set_yticks(y); ax.set_yticklabels(labs,fontsize=7); ax.set_xlim(0,1)
ax.axvline(1.0,color=GREY,ls=":",lw=.8); ax.set_xlabel("Tier Jaccard under resampling")
ax.set_title("b   The candidate tier is not stable",loc="left",fontsize=8.5,fontweight="bold")

ax=fig.add_subplot(gs[1,1])
for prot,w,col,mk in (("H",9,NAVY,"o"),("H",15,TEAL,"s"),("F",9,AMBER,"^"),("F",15,RUST,"d")):
    c=d[prot]["window_%d"%w]["sample_size_curve"]
    ax.plot([x["n"] for x in c],[x["tier_jaccard_mean"] for x in c],mk+"-",color=col,ms=3,lw=1.1,label="%s %d-mer"%(prot,w))
ax.set_xscale("log"); ax.set_xlabel("Sequences sampled (n)"); ax.set_ylabel("Tier Jaccard",fontsize=7)
ax.axhline(0.8,color=GREY,ls=":",lw=.8); ax.legend(frameon=False,fontsize=6.3,loc="upper left")
ax.set_title("c   Tier recovery vs sample size",loc="left",fontsize=8.5,fontweight="bold")

ax=fig.add_subplot(gs[2,0])
g9=d["H"]["window_9"]["genotype_shift"]; x=np.arange(len(g9)); wd=.38
ax.bar(x-wd/2,[g["tier_jaccard_vs_pooled"] for g in g9],wd,color=NAVY,label="H 9-mer")
gf=d["F"]["window_9"]["genotype_shift"]
gmap={g["genotype"]:g["tier_jaccard_vs_pooled"] for g in gf}
ax.bar(x+wd/2,[gmap.get(g["genotype"],0) for g in g9],wd,color=TEAL,label="F 9-mer")
ax.set_xticks(x); ax.set_xticklabels(["%s\nn=%d"%(g["genotype"],g["n"]) for g in g9],fontsize=6.5)
ax.set_ylim(0,1); ax.set_ylabel("Tier Jaccard vs pooled",fontsize=7); ax.legend(frameon=False,fontsize=6.3)
ax.set_title("d   No transfer across genotypes",loc="left",fontsize=8.5,fontweight="bold")

ax=fig.add_subplot(gs[2,1])
keys=[("H",9),("H",15),("F",9),("F",15)]
frac=[d[p]["window_%d"%w]["n_distinct_scores"]/d[p]["window_%d"%w]["n_windows"] for p,w in keys]
tied=[d[p]["window_%d"%w]["n_tied_with_best"] for p,w in keys]
ax.bar(np.arange(4),frac,.55,color=TEAL)
for i,(f,t) in enumerate(zip(frac,tied)):
    ax.text(i,f+.03,"%d tied\nat best"%t,ha="center",fontsize=5.8)
ax.set_xticks(np.arange(4)); ax.set_xticklabels(["H 9","H 15","F 9","F 15"],fontsize=7)
ax.set_ylabel("Distinct scores / windows",fontsize=7); ax.set_ylim(0,1.15)
ax.set_title("e   Score degeneracy",loc="left",fontsize=8.5,fontweight="bold")

fig.savefig(os.path.join(FIG,"Figure1.png"),dpi=400,bbox_inches="tight")
fig.savefig(os.path.join(FIG,"Figure1.pdf"),bbox_inches="tight")
print("Figure1 rebuilt")
