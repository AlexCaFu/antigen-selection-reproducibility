import json, numpy as np, itertools, statistics as st, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
BLUE="#0072B2"; VERM="#D55E00"; GREEN="#009E73"; ORANGE="#E69F00"; SKY="#56B4E9"
INK="#222222"; MUTED="#777777"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":0.6,
 "axes.edgecolor":"#999999","xtick.color":MUTED,"ytick.color":MUTED,"axes.labelcolor":INK,
 "text.color":INK,"legend.frameon":False,"savefig.dpi":400})
R=json.load(open("results/epitope_recovery_null.json"))
SC=["modal","shannon","relent","jsd","blosum"]
LAB={"modal":"modal\nfrequency","shannon":"Shannon","relent":"relative\nentropy","jsd":"JSD","blosum":"BLOSUM62"}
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
inc=[k for k,v in R.items() if v.get("included")]
allk=sorted(R, key=lambda k:-R[k]["fraction_covered"])

fig=plt.figure(figsize=(7.2,8.4))
gs=fig.add_gridspec(2,1,height_ratios=[1.75,1.0],hspace=0.30)

ax=fig.add_subplot(gs[0])
y=np.arange(len(allk))
cols=[BLUE if R[k].get("included") else "#CCCCCC" for k in allk]
ax.barh(y,[R[k]["fraction_covered"] for k in allk],color=cols,height=0.72,zorder=3)
ax.axvline(1.0,color=MUTED,linewidth=0.7,linestyle=(0,(4,3)),zorder=2)
ax.set_yticks(y); ax.set_yticklabels([nm(k) for k in allk],fontsize=6.6)
ax.invert_yaxis(); ax.set_xlim(0,1.04); ax.set_xlabel("fraction of reference positions covered by a mapped epitope")
ax.grid(axis="x",color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)
ax.text(0.985,0.03,"blue: enough uncovered windows to test (%d)\ngrey: coverage saturated, no contrast (%d)"%(
        len(inc),len(allk)-len(inc)),transform=ax.transAxes,fontsize=6.6,color=INK,
        va="bottom",ha="right")
ax.set_title("a",loc="left",fontweight="bold",fontsize=10)

ax=fig.add_subplot(gs[1])
rng=np.random.default_rng(5)
for i,sc in enumerate(SC):
    z=np.array([R[k]["scores"][sc]["z"] for k in inc])
    x=i+rng.uniform(-0.17,0.17,len(z))
    ax.scatter(x,z,s=22,facecolor=COL[sc],edgecolor="white",linewidth=0.5,zorder=3)
    m=float(np.median(z)); ax.plot([i-0.30,i+0.30],[m,m],color=INK,linewidth=1.6,zorder=4)
    ax.text(i,-1.5,"%.2f"%m,ha="center",fontsize=6.6,color=INK)
ax.axhline(0,color=MUTED,linewidth=0.8,zorder=2)
ax.axhline(1.96,color=MUTED,linewidth=0.7,linestyle=(0,(3,3)),zorder=2)
ax.text(4.46,2.06,"1.96",fontsize=6,color=MUTED,ha="right")
ax.set_xticks(range(5)); ax.set_xticklabels([LAB[s] for s in SC],fontsize=6.8)
ax.set_ylabel("recovery above the circular-shift null, in null SD")
ax.set_ylim(-2.0,5.2); ax.set_xlim(-0.6,4.6)
ax.grid(axis="y",color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)
ax.text(0.015,0.965,"one point per antigen, %d antigens from 7 virus families;\nmedian printed below each score"%len(inc),
        transform=ax.transAxes,fontsize=6.4,color=MUTED,va="top")
ax.set_title("b",loc="left",fontweight="bold",fontsize=10)
fig.savefig("figures/Figure6_epitope_recovery.png",bbox_inches="tight")
fig.savefig("figures/Figure6_epitope_recovery.pdf",bbox_inches="tight")
print("ok")
