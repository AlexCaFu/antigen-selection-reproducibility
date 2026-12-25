import json, os, sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy.stats import f as fdist
RES,FIG=sys.argv[1],sys.argv[2]; os.makedirs(FIG,exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":.8,
                     "axes.spines.top":False,"axes.spines.right":False})
NAVY,TEAL,AMBER,RUST,GREY="#1f3a5f","#2a9d8f","#e9c46a","#c1534a","#8a8f98"
d=json.load(open(os.path.join(RES,"full_panel.json")))
sat=json.load(open(os.path.join(RES,"panel_saturation.json")))
FAM={"InfluenzaA_H1_HA":"Orthomyxo","InfluenzaA_H3_HA":"Orthomyxo","InfluenzaA_H5_HA":"Orthomyxo",
"InfluenzaA_N2_NA":"Orthomyxo","InfluenzaB_HA":"Orthomyxo","DENV1_E":"Flavi_DENV","DENV2_E":"Flavi_DENV",
"DENV3_E":"Flavi_DENV","DENV4_E":"Flavi_DENV","JEV_E":"Flavi_other","WNV_E":"Flavi_other",
"Measles_H":"Paramyxo_MeV","Measles_F":"Paramyxo_MeV","Mumps_HN":"Paramyxo_MuV","Mumps_F":"Paramyxo_MuV",
"RSV_F":"Pneumo","RSV_G":"Pneumo","Rotavirus_VP4":"Reo","Rotavirus_VP7":"Reo","SARSCoV2_S":"Corona",
"SARSCoV2_N":"Corona","Rubella_E1":"Matona","CHIKV_E1":"Toga","HBV_HBsAg":"Hepadna","HPV16_L1":"Papilloma",
"Rabies_G":"Rhabdo","Polio_VP1":"Picorna_Polio","EV71_VP1":"Picorna_EV","Ebola_GP":"Filo",
"CMV_gB":"Herpes","VZV_gE":"Herpes"}
R=[]
for k,v in d.items():
    if v.get("excluded"): continue
    w=v["full"]["window_9"]
    R.append(dict(name=k,fam=FAM.get(k,k),x=w["distinct_score_fraction"],y=w["tier_jaccard_bootstrap_mean"],
                  lo=w["tier_jaccard_bootstrap_ci95"][0],hi=w["tier_jaccard_bootstrap_ci95"][1],
                  tsize=w["tier_size"],n=v["full"]["n"]))
x=np.array([r["x"] for r in R]); y=np.array([r["y"] for r in R])
co=np.polyfit(x,y,2); xs=np.linspace(x.min(),x.max(),200)

fig=plt.figure(figsize=(7.2,6.4)); gs=GridSpec(2,2,figure=fig,hspace=.52,wspace=.34,height_ratios=[1.15,1])
ax=fig.add_subplot(gs[0,:])
ax.axvspan(0,0.2,color=AMBER,alpha=.13); ax.axvspan(0.3,0.7,color=RUST,alpha=.13); ax.axvspan(0.8,1.0,color=TEAL,alpha=.13)
ax.plot(xs,np.polyval(co,xs),color=NAVY,lw=1.6,zorder=2)
ax.scatter(x,y,s=26,color=NAVY,alpha=.85,zorder=3,edgecolor="white",linewidth=.5)
for lab,xx,yy,dx,dy in [("Rotavirus VP7",.943,.984,-.17,.02),("Influenza A H3 HA",.950,.960,-.21,-.05),
                        ("VZV gE",.013,.940,.03,.01),("DENV4 E",.335,.379,.03,-.01),
                        ("Polio VP1",.588,.432,-.14,-.035),("Measles F",.269,.538,-.10,.045)]:
    ax.annotate(lab,(xx,yy),xytext=(xx+dx,yy+dy),fontsize=6,color="#333")
ax.text(.10,1.05,"degenerate",ha="center",fontsize=6.5,color="#8a6d1f")
ax.text(.50,1.05,"intermediate",ha="center",fontsize=6.5,color=RUST)
ax.text(.90,1.05,"resolved",ha="center",fontsize=6.5,color=TEAL)
ax.set_xlim(-.02,1.02); ax.set_ylim(.3,1.12)
ax.set_xlabel("Distinct score fraction (distinct window scores / windows)")
ax.set_ylabel("Tier Jaccard under resampling")
ax.set_title("a   Reproducibility is U-shaped in score resolution (k = 31 antigens)",loc="left",fontsize=8.5,fontweight="bold")
ax.text(.02,.36,"quadratic $R^2$ = 0.52, $F$ = 25.3, $p$ < 0.0001",ha="left",fontsize=6.6,color="#444")

ax=fig.add_subplot(gs[1,0])
ax.scatter(x,[r["tsize"] for r in R],s=22,color=TEAL,alpha=.85,edgecolor="white",linewidth=.5)
ax.set_yscale("log"); ax.set_xlabel("Distinct score fraction"); ax.set_ylabel("Tier size (windows)",fontsize=7)
ax.axhline(20,color=GREY,ls=":",lw=.8); ax.text(.02,22.5,"k = 20",fontsize=6,color=GREY)
ax.set_title("b   Why low resolution looks stable",loc="left",fontsize=8.5,fontweight="bold")

ax=fig.add_subplot(gs[1,1])
S=[(k,v) for k,v in sat.items() if v.get("usable_accession")]
S.sort(key=lambda kv:kv[1]["coverage_pct"])
vals=[v["coverage_pct"] for _,v in S]
cols=[TEAL if v["coverage_pct"]>=96 else NAVY for _,v in S]
ax.barh(np.arange(len(S)),vals,color=cols,height=.75)
ax.axvline(96,color=RUST,ls="--",lw=.9)
ax.set_yticks(np.arange(len(S))); ax.set_yticklabels([k.replace("_"," ") for k,_ in S],fontsize=4.9)
ax.set_xlabel("Positions covered by an IEDB epitope (%)",fontsize=7); ax.set_xlim(0,105)
ax.set_title("c   Database coverage ranges 9.5% to 100%",loc="left",fontsize=8.5,fontweight="bold")
fig.savefig(os.path.join(FIG,"Figure1_panel.png"),dpi=400,bbox_inches="tight")
fig.savefig(os.path.join(FIG,"Figure1_panel.pdf"),bbox_inches="tight")

fig2,ax=plt.subplots(figsize=(4.2,6.0))
Rs=sorted(R,key=lambda r:r["y"]); yy=np.arange(len(Rs))
for i,r in enumerate(Rs):
    ax.plot([r["lo"],r["hi"]],[i,i],color=GREY,lw=1.5,solid_capstyle="round")
    c=TEAL if r["x"]>0.8 else (AMBER if r["x"]<0.2 else RUST)
    ax.plot(r["y"],i,"o",color=c,ms=4,zorder=3)
ax.set_yticks(yy); ax.set_yticklabels(["%s  (n=%s)"%(r["name"].replace("_"," "),format(r["n"],",")) for r in Rs],fontsize=5.6)
ax.set_xlabel("Tier Jaccard under 1,000 bootstrap resamples"); ax.set_xlim(0,1.02)
ax.axvline(1.0,color=GREY,ls=":",lw=.8)
ax.set_title("Candidate-tier reproducibility across 31 viral antigens",loc="left",fontsize=8.5,fontweight="bold")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([],[],marker="o",ls="",color=TEAL,label="resolved (>0.8)"),
                   Line2D([],[],marker="o",ls="",color=RUST,label="intermediate"),
                   Line2D([],[],marker="o",ls="",color=AMBER,label="degenerate (<0.2)")],
          frameon=False,fontsize=6,loc="lower right")
fig2.savefig(os.path.join(FIG,"Figure2_forest.png"),dpi=400,bbox_inches="tight")
fig2.savefig(os.path.join(FIG,"Figure2_forest.pdf"),bbox_inches="tight")
print("figures written")
