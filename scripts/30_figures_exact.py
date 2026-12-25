"""Manuscript figures built from the exact result files only."""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import kendalltau
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)

# Okabe-Ito subset, validated: worst adjacent CVD dE 11.0 (deutan), 25.8 normal.
BLUE="#0072B2"; VERM="#D55E00"; GREEN="#009E73"; INK="#222222"; MUTED="#777777"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":0.6,
  "axes.edgecolor":"#999999","xtick.color":MUTED,"ytick.color":MUTED,
  "axes.labelcolor":INK,"text.color":INK,"xtick.major.width":0.6,"ytick.major.width":0.6,
  "legend.frameon":False,"savefig.dpi":400,"figure.dpi":140})

E=json.load(open("results/panel_exact.json"))
Bs=json.load(open("results/rbo_self_baseline.json"))
RB=json.load(open("results/rbo_tieaware.json"))
MV=json.load(open("results/panel_exact.json"))
RS=json.load(open("results/redundancy_sensitivity.json"))

NICE={"InfluenzaA_H1_HA":"IAV H1 HA","InfluenzaA_H3_HA":"IAV H3 HA","InfluenzaA_H5_HA":"IAV H5 HA",
"InfluenzaA_N2_NA":"IAV N2 NA","InfluenzaB_HA":"IBV HA","SARSCoV2_S":"SARS-CoV-2 S",
"SARSCoV2_N":"SARS-CoV-2 N","HBV_HBsAg":"HBV HBsAg","HPV16_L1":"HPV16 L1","HPV18_L1":"HPV18 L1",
"Rabies_G":"RABV G","Polio_VP1":"PV VP1","Rotavirus_VP7":"RVA VP7","Rotavirus_VP4":"RVA VP4",
"VZV_gE":"VZV gE","JEV_E":"JEV E","DENV1_E":"DENV-1 E","DENV2_E":"DENV-2 E","DENV3_E":"DENV-3 E",
"DENV4_E":"DENV-4 E","Mumps_F":"MuV F","Mumps_HN":"MuV HN","Ebola_GP":"EBOV GP","CMV_gB":"HCMV gB",
"CHIKV_E1":"CHIKV E1","WNV_E":"WNV E","EV71_VP1":"EV-A71 VP1","RSV_F":"RSV F","RSV_G":"RSV G",
"Rubella_E1":"RUBV E1","Measles_H":"MeV H","Measles_F":"MeV F","HAV_VP1":"HAV VP1",
"HEV_ORF2":"HEV ORF2","HIV1_gp120":"HIV-1 gp120"}
nm=lambda k: NICE.get(k,k.replace("_"," "))

rows=[]
for k,v in Bs.items():
    for w in (9,15):
        r=v["window_%d"%w]
        rows.append(dict(ag=k,w=w,df=r["distinct_score_fraction"],tied=r["n_tied_with_best"],
          base=r["rbo_self_p95"],boot=r["rbo_bootstrap_p95"],deg=r["degeneracy_gap"],
          samp=r["sampling_gap"],tj=E[k]["full"]["window_%d"%w]["tier_jaccard_bootstrap_mean"],
          n=E[k]["full"]["n"]))

# ============================== Figure 1 ==============================
fig=plt.figure(figsize=(7.2,6.6))
gs=fig.add_gridspec(2,2,height_ratios=[1,1.25],hspace=0.42,wspace=0.30)

# (a) the two components against score resolution
ax=fig.add_subplot(gs[0,0])
x=np.array([r["df"] for r in rows])
ax.scatter(x,[r["deg"] for r in rows],s=20,facecolor=VERM,edgecolor="white",linewidth=0.5,
           marker="o",label="degeneracy",zorder=3)
ax.scatter(x,[r["samp"] for r in rows],s=20,facecolor=BLUE,edgecolor="white",linewidth=0.5,
           marker="^",label="sampling",zorder=3)
# The annotation must not be recomputed here. Pooling `rows` spans both widths
# and so counts each antigen twice, and scipy's p-value ignores the virus-family
# clustering that the inference uses. Read the width-9 values and their cluster
# bootstrap intervals from the deposited inference file. See AUDIT.md defect 26.
_ci=json.load(open("results/cluster_aware_inference.json"))
_t=_ci.get("tests",_ci)
_deg=_t["H1_w9"]; _samp=_t["H2_w9"]
ax.set_xlabel("distinct score fraction"); ax.set_ylabel("contribution to 1 minus RBO")
ax.set_ylim(-0.04,1.0); ax.set_xlim(-0.03,1.03)
ax.grid(axis="y",color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)
_dci=_deg.get("ci95_cluster_bootstrap",_deg.get("ci95"))
_sci=_samp.get("ci95_cluster_bootstrap",_samp.get("ci95"))
ax.text(0.97,0.95,r"degeneracy $\tau_b$=%.2f [%.2f, %.2f]"%(_deg["tau_b"],_dci[0],_dci[1]),
        transform=ax.transAxes,ha="right",va="top",fontsize=7,color=VERM)
ax.text(0.97,0.86,r"sampling $\tau_b$=%.2f [%.2f, %.2f]"%(_samp["tau_b"],_sci[0],_sci[1]),
        transform=ax.transAxes,ha="right",va="top",fontsize=7,color=BLUE)
ax.text(0.97,0.77,"width 9; bootstrap over 14 virus families",transform=ax.transAxes,
        ha="right",va="top",fontsize=6,color="#555555")
ax.legend(loc="upper center",fontsize=7,handletextpad=0.3,ncol=2,bbox_to_anchor=(0.45,1.16))
ax.set_title("a",loc="left",fontweight="bold",fontsize=10,pad=14)

# (b) set overlap against top-weighted agreement
ax=fig.add_subplot(gs[0,1])
tj=np.array([r["tj"] for r in rows]); bo=np.array([r["boot"] for r in rows])
sc=ax.scatter(tj,bo,c=x,cmap="viridis",s=22,edgecolor="white",linewidth=0.5,
              vmin=0,vmax=1,zorder=3)
ax.plot([0,1],[0,1],color=MUTED,linewidth=0.8,linestyle=(0,(4,3)),zorder=2)
cb=fig.colorbar(sc,ax=ax,fraction=0.046,pad=0.03); cb.set_label("distinct score fraction",fontsize=7)
cb.ax.tick_params(labelsize=6,width=0.5)
ax.set_xlabel("tier Jaccard"); ax.set_ylabel("RBO, p = 0.95")
ax.set_xlim(0,1.02); ax.set_ylim(0,1.02)
ax.grid(color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)
worst=max(rows,key=lambda r:r["tj"]-r["boot"])
ax.annotate(nm(worst["ag"]),(worst["tj"],worst["boot"]),xytext=(-6,16),textcoords="offset points",
            fontsize=6.5,color=INK,ha="right",
            arrowprops=dict(arrowstyle="-",linewidth=0.5,color=MUTED))
ax.text(0.04,0.96,"points below the diagonal:\nstable tier, arbitrary order",transform=ax.transAxes,
        fontsize=6.5,va="top",color=MUTED)
ax.set_title("b",loc="left",fontweight="bold",fontsize=10,pad=14)

# (c) stacked decomposition, width 9, ordered by score resolution
ax=fig.add_subplot(gs[1,:])
r9=sorted([r for r in rows if r["w"]==9],key=lambda r:r["df"])
lab=[nm(r["ag"]) for r in r9]; pos=np.arange(len(r9))
kept=np.array([r["boot"] for r in r9]); samp=np.array([r["samp"] for r in r9])
deg=np.array([r["deg"] for r in r9])
G=0.004   # surface gap between stacked segments
ax.bar(pos,kept,color=GREEN,width=0.74,label="RBO retained",zorder=3)
ax.bar(pos,samp,bottom=kept+G,color=BLUE,width=0.74,label="lost to sampling",zorder=3)
ax.bar(pos,deg,bottom=kept+samp+2*G,color=VERM,width=0.74,label="lost to degeneracy",zorder=3)
ax.set_xticks(pos); ax.set_xticklabels(lab,rotation=55,ha="right",fontsize=6.5)
ax.set_ylabel("share of top-weighted agreement"); ax.set_ylim(0,1.03); ax.set_xlim(-0.8,len(r9)-0.2)
ax.grid(axis="y",color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)
ax.legend(loc="upper left",fontsize=7,ncol=3,handlelength=1.1,handletextpad=0.4,
          bbox_to_anchor=(0.0,1.13))
ax.set_title("c",loc="left",fontweight="bold",fontsize=10,pad=16)
fig.savefig("figures/Figure1_decomposition.png",bbox_inches="tight")
fig.savefig("figures/Figure1_decomposition.pdf",bbox_inches="tight")
plt.close(fig)

# ============================== Figure 2 ==============================
r9=sorted([r for r in rows if r["w"]==9],key=lambda r:r["boot"])
fig,ax=plt.subplots(figsize=(4.6,6.4))
y=np.arange(len(r9))
for i,r in enumerate(r9):
    ci=RB[r["ag"]]["window_9"]["rbo_p95_ci95"]
    ax.plot(ci,[i,i],color="#BBBBBB",linewidth=1.4,solid_capstyle="round",zorder=2)
ax.scatter([r["base"] for r in r9],y,marker="|",s=70,color=VERM,linewidth=1.2,
           label="tie-breaking baseline",zorder=4)
ax.scatter([r["boot"] for r in r9],y,s=26,facecolor=BLUE,edgecolor="white",linewidth=0.6,
           label="RBO with sampling",zorder=5)
ax.set_yticks(y); ax.set_yticklabels([nm(r["ag"]) for r in r9],fontsize=7)
ax.set_xlabel("expected RBO, p = 0.95, width 9"); ax.set_xlim(-0.02,1.05)
ax.set_ylim(-0.8,len(r9)-0.2)
ax.grid(axis="x",color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)
ax.legend(loc="lower right",fontsize=7,handletextpad=0.4)
fig.savefig("figures/Figure2_rbo_forest.png",bbox_inches="tight")
fig.savefig("figures/Figure2_rbo_forest.pdf",bbox_inches="tight")
plt.close(fig)

# ============================== Figure 3 ==============================
fig,axes=plt.subplots(1,2,figsize=(7.2,3.4))
ax=axes[0]
mv=[(k,v["matched_n1000_variance"]["window_9"]) for k,v in E.items()
    if not v.get("excluded") and "matched_n1000_variance" in v]
mv.sort(key=lambda t:t[1]["tier_jaccard_across_draws_mean"])
y=np.arange(len(mv))
for i,(k,r) in enumerate(mv):
    ax.plot([r["tier_jaccard_across_draws_min"],r["tier_jaccard_across_draws_max"]],[i,i],
            color="#DDDDDD",linewidth=2.6,solid_capstyle="round",zorder=2)
    ax.plot(r["tier_jaccard_across_draws_ci95"],[i,i],color=BLUE,linewidth=1.4,
            solid_capstyle="round",zorder=3)
ax.scatter([r["tier_jaccard_across_draws_mean"] for _,r in mv],y,s=16,facecolor=INK,
           edgecolor="white",linewidth=0.5,zorder=4)
ax.set_yticks(y); ax.set_yticklabels([nm(k) for k,_ in mv],fontsize=6.5)
ax.set_xlabel("tier Jaccard across 30 subsamples of n = 1000")
ax.set_xlim(0,1.02); ax.set_ylim(-0.8,len(mv)-0.2)
ax.grid(axis="x",color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)
ax.legend(handles=[Line2D([0],[0],color="#DDDDDD",lw=2.6,label="full range"),
                   Line2D([0],[0],color=BLUE,lw=1.4,label="95% interval"),
                   Line2D([0],[0],marker="o",color="none",markerfacecolor=INK,
                          markeredgecolor="white",markersize=4.5,label="mean")],
          loc="lower right",fontsize=6.5,handletextpad=0.5)
ax.set_title("a",loc="left",fontweight="bold",fontsize=10)

ax=axes[1]
rs=[(k,v) for k,v in RS.items() if not v.get("excluded")]
rec=np.array([v["window_9"]["records"]["mean"] for _,v in rs])
dis=np.array([v["window_9"]["distinct"]["mean"] for _,v in rs])
red=np.array([1-v["n_distinct"]/v["n"] for _,v in rs])
sc=ax.scatter(rec,dis,c=red,cmap="viridis",s=24,edgecolor="white",linewidth=0.5,
              vmin=0,vmax=1,zorder=3)
ax.plot([0,1],[0,1],color=MUTED,linewidth=0.8,linestyle=(0,(4,3)),zorder=2)
cb=fig.colorbar(sc,ax=ax,fraction=0.046,pad=0.03)
cb.set_label("redundant record fraction",fontsize=7); cb.ax.tick_params(labelsize=6,width=0.5)
ax.set_xlabel("tier Jaccard, record as unit"); ax.set_ylabel("tier Jaccard, distinct sequence as unit")
ax.set_xlim(0.2,1.03); ax.set_ylim(0.2,1.03)
ax.grid(color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)
wi=int(np.argmax(rec-dis))
ax.annotate(nm(rs[wi][0]),(rec[wi],dis[wi]),xytext=(10,-12),textcoords="offset points",
            fontsize=6.5,arrowprops=dict(arrowstyle="-",linewidth=0.5,color=MUTED))
ax.set_title("b",loc="left",fontweight="bold",fontsize=10)
fig.tight_layout()
fig.savefig("figures/Figure3_variance_sources.png",bbox_inches="tight")
fig.savefig("figures/Figure3_variance_sources.pdf",bbox_inches="tight")
plt.close(fig)
print("figures written")
