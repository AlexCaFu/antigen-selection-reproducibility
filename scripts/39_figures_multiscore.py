import json, numpy as np, itertools, statistics as st, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
BLUE="#0072B2"; VERM="#D55E00"; GREEN="#009E73"; ORANGE="#E69F00"; SKY="#56B4E9"
INK="#222222"; MUTED="#777777"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":0.6,
 "axes.edgecolor":"#999999","xtick.color":MUTED,"ytick.color":MUTED,"axes.labelcolor":INK,
 "text.color":INK,"legend.frameon":False,"savefig.dpi":400})
M=json.load(open("results/multiscore.json"))
A=json.load(open("results/between_score_agreement.json"))
IN=json.load(open("results/multiscore_inference.json"))["tests"]
SC=["modal","shannon","relent","jsd","blosum"]
LAB={"modal":"modal\nfrequency","shannon":"Shannon","relent":"relative\nentropy","jsd":"JSD","blosum":"BLOSUM62"}
SHORT={"modal":"modal","shannon":"Shannon","relent":"rel. entropy","jsd":"JSD","blosum":"BLOSUM62"}
COL={"modal":VERM,"shannon":ORANGE,"relent":BLUE,"jsd":SKY,"blosum":GREEN}
NICE={"InfluenzaA_H1_HA":"IAV H1 HA","InfluenzaA_H3_HA":"IAV H3 HA","InfluenzaA_H5_HA":"IAV H5 HA",
"InfluenzaA_N2_NA":"IAV N2 NA","InfluenzaB_HA":"IBV HA","SARSCoV2_S":"SARS-CoV-2 S","SARSCoV2_N":"SARS-CoV-2 N",
"HBV_HBsAg":"HBV HBsAg","HPV16_L1":"HPV16 L1","Rabies_G":"RABV G","Polio_VP1":"PV VP1",
"Rotavirus_VP7":"RVA VP7","Rotavirus_VP4":"RVA VP4","VZV_gE":"VZV gE","JEV_E":"JEV E",
"DENV1_E":"DENV-1 E","DENV2_E":"DENV-2 E","DENV3_E":"DENV-3 E","DENV4_E":"DENV-4 E",
"Mumps_F":"MuV F","Mumps_HN":"MuV HN","Ebola_GP":"EBOV GP","CMV_gB":"HCMV gB","CHIKV_E1":"CHIKV E1",
"WNV_E":"WNV E","EV71_VP1":"EV-A71 VP1","RSV_F":"RSV F","RSV_G":"RSV G","Rubella_E1":"RUBV E1",
"Measles_H":"MeV H","Measles_F":"MeV F"}
nm=lambda k: NICE.get(k,k.replace("_"," "))
ags=sorted(k for k,v in M.items() if not v.get("excluded"))
W=9
def strip(ax,data,ylab,ylim=(-0.03,1.05)):
    rng=np.random.default_rng(3)
    for i,sc in enumerate(SC):
        v=np.array(data[sc]); x=i+rng.uniform(-0.17,0.17,len(v))
        ax.scatter(x,v,s=13,facecolor=COL[sc],edgecolor="white",linewidth=0.4,zorder=3,alpha=0.95)
        m=float(np.median(v))
        ax.plot([i-0.30,i+0.30],[m,m],color=INK,linewidth=1.5,zorder=4)
    ax.set_xticks(range(5)); ax.set_xticklabels([LAB[s] for s in SC],fontsize=6.8)
    ax.set_ylabel(ylab); ax.set_ylim(*ylim); ax.set_xlim(-0.6,4.6)
    ax.grid(axis="y",color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)

# ================= Figure 2: score comparison =================
fig=plt.figure(figsize=(7.2,5.4))
gs=fig.add_gridspec(2,2,height_ratios=[1,1.05],hspace=0.45,wspace=0.46)
ax=fig.add_subplot(gs[0,0])
strip(ax,{s:[M[a]["scores"][s]["window_%d"%W]["distinct_score_fraction"] for a in ags] for s in SC},
      "distinct score fraction")
ax.set_title("a",loc="left",fontweight="bold",fontsize=10)
ax=fig.add_subplot(gs[0,1])
strip(ax,{s:[M[a]["scores"][s]["window_%d"%W]["rbo_bootstrap_mean"] for a in ags] for s in SC},
      "within-score RBO")
ax.set_title("b",loc="left",fontweight="bold",fontsize=10)
ax=fig.add_subplot(gs[1,0])
G=np.full((5,5),np.nan)
for i,a in enumerate(SC):
    for j,b in enumerate(SC):
        if i==j: G[i,j]=st.median([M[n]["scores"][a]["window_%d"%W]["rbo_bootstrap_mean"] for n in ags])
        elif i<j:
            k="%s|%s"%(a,b); G[i,j]=G[j,i]=st.median([A[n]["window_%d"%W][k]["rbo"] for n in ags])
im=ax.imshow(G,cmap="viridis",vmin=0,vmax=1)
for i in range(5):
    for j in range(5):
        ax.text(j,i,"%.2f"%G[i,j],ha="center",va="center",fontsize=6.4,
                color="white" if G[i,j]<0.62 else "#111111")
ax.set_xticks(range(5)); ax.set_xticklabels([SHORT[s] for s in SC],rotation=38,ha="right",fontsize=6.6)
ax.set_yticks(range(5)); ax.set_yticklabels([SHORT[s] for s in SC],fontsize=6.6)
cb=fig.colorbar(im,ax=ax,fraction=0.040,pad=0.02); cb.set_label("median RBO",fontsize=6.5,labelpad=1)
cb.ax.tick_params(labelsize=6,width=0.5)
ax.set_title("c",loc="left",fontweight="bold",fontsize=10)
ax=fig.add_subplot(gs[1,1])
wi=[st.median([M[a]["scores"][s]["window_%d"%W]["rbo_bootstrap_mean"] for s in SC]) for a in ags]
be=[st.median([A[a]["window_%d"%W]["%s|%s"%(p,q)]["rbo"] for p,q in itertools.combinations(SC,2)]) for a in ags]
ax.scatter(wi,be,s=24,facecolor=BLUE,edgecolor="white",linewidth=0.5,zorder=3)
ax.plot([0,1],[0,1],color=MUTED,linewidth=0.8,linestyle=(0,(4,3)),zorder=2)
offs={"Measles_H":(-34,28),"Measles_F":(-40,8)}
for a,x,y in zip(ags,wi,be):
    if a in offs:
        ax.annotate(nm(a),(x,y),xytext=offs[a],textcoords="offset points",fontsize=6.3,ha="right",
                    arrowprops=dict(arrowstyle="-",linewidth=0.4,color=MUTED))
ax.set_xlabel("within-score reproducibility"); ax.set_ylabel("between-score agreement")
ax.set_xlim(0,1.03); ax.set_ylim(0,1.03)
ax.grid(color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)
q=IN["Q1_w9"]
ax.text(0.04,0.97,"median gap %.3f\n95%% CI %.3f to %.3f\nall %d antigens below the diagonal"%(
        q["point"],q["ci95"][0],q["ci95"][1],q["n_antigens_positive"]),
        transform=ax.transAxes,fontsize=6.2,va="top",color=MUTED)
ax.set_title("d",loc="left",fontweight="bold",fontsize=10)
fig.savefig("figures/Figure2_score_comparison.png",bbox_inches="tight")
fig.savefig("figures/Figure2_score_comparison.pdf",bbox_inches="tight")
plt.close(fig)

# ================= Figure 5: measles across scores =================
fig,axes=plt.subplots(1,2,figsize=(7.2,3.1))
for ax,ag in zip(axes,["Measles_H","Measles_F"]):
    base=[M[ag]["scores"][s]["window_%d"%W]["rbo_self_baseline"] for s in SC]
    # Bootstrap means for the measles panel are taken from the 3,000 resample
    # run, whose Monte Carlo standard error is below 0.002, so the figure and
    # Table 3 carry the same values. The 400 resample run is not used here.
    _MC=json.load(open("results/bootstrap_mcse.json"))
    _nm={"Measles_H":"MeV H","Measles_F":"MeV F"}[ag]
    boot=[_MC["%s|%s|w%d"%(_nm,s,W)]["B3000"]["mean"] for s in SC]
    y=np.arange(5)
    for i,s in enumerate(SC):
        ax.plot([boot[i],base[i]],[i,i],color="#DDDDDD",linewidth=2.4,solid_capstyle="round",zorder=2)
    ax.scatter(base,y,marker="|",s=80,color=VERM,linewidth=1.3,zorder=4,label="tie-breaking baseline")
    ax.scatter(boot,y,s=28,facecolor=BLUE,edgecolor="white",linewidth=0.6,zorder=5,label="with sampling")
    for i,s in enumerate(SC):
        ax.text(0.015,i+0.30,"distinct %.2f"%M[ag]["scores"][s]["window_%d"%W]["distinct_score_fraction"],
                fontsize=5.9,color=MUTED,va="center")
    ax.set_yticks(y); ax.set_yticklabels([SHORT[s] for s in SC],fontsize=7)
    ax.set_xlim(0,1.06); ax.set_ylim(-0.6,4.7); ax.set_xlabel("expected RBO, width 9")
    ax.set_title(nm(ag),fontsize=9,loc="left")
    ax.grid(axis="x",color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)

# between-score agreement annotation
ja=A["Measles_H"]["window_9"]["modal|relent"]["tier_jaccard"]
axes[0].text(0.03,-0.42,"modal against relative entropy: tier Jaccard %.2f"%ja,
             transform=axes[0].transAxes,fontsize=6.3,color=INK)
jb=A["Measles_F"]["window_9"]["modal|relent"]["tier_jaccard"]
axes[1].text(0.03,-0.42,"modal against relative entropy: tier Jaccard %.2f"%jb,
             transform=axes[1].transAxes,fontsize=6.3,color=INK)
fig.tight_layout()
fig.legend(handles=[Line2D([0],[0],marker="|",color=VERM,linestyle="none",markersize=9,
                           markeredgewidth=1.3,label="tie-breaking baseline, no resampling"),
                    Line2D([0],[0],marker="o",color="none",markerfacecolor=BLUE,
                           markeredgecolor="white",markersize=5,label="with sampling")],
           loc="lower center",ncol=2,fontsize=7,bbox_to_anchor=(0.5,-0.10),handletextpad=0.5,
           columnspacing=2.2)
fig.savefig("figures/Figure5_measles_scores.png",bbox_inches="tight")
fig.savefig("figures/Figure5_measles_scores.pdf",bbox_inches="tight")
print("figures written")
