import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
BLUE="#0072B2"; VERM="#D55E00"; GREEN="#009E73"; INK="#222222"; MUTED="#777777"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":0.6,
  "axes.edgecolor":"#999999","xtick.color":MUTED,"ytick.color":MUTED,
  "axes.labelcolor":INK,"text.color":INK,"legend.frameon":False,"savefig.dpi":400})
C=json.load(open("results/sample_size_curves.json"))
G=json.load(open("results/score_grid_saturation.json"))
NICE={"InfluenzaA_H1_HA":"IAV H1 HA","InfluenzaA_H3_HA":"IAV H3 HA","InfluenzaA_H5_HA":"IAV H5 HA",
"InfluenzaA_N2_NA":"IAV N2 NA","InfluenzaB_HA":"IBV HA","SARSCoV2_S":"SARS-CoV-2 S","SARSCoV2_N":"SARS-CoV-2 N",
"HBV_HBsAg":"HBV HBsAg","HPV16_L1":"HPV16 L1","Rabies_G":"RABV G","Polio_VP1":"PV VP1",
"Rotavirus_VP7":"RVA VP7","Rotavirus_VP4":"RVA VP4","VZV_gE":"VZV gE","JEV_E":"JEV E",
"DENV1_E":"DENV-1 E","DENV2_E":"DENV-2 E","DENV3_E":"DENV-3 E","DENV4_E":"DENV-4 E",
"Mumps_F":"MuV F","Mumps_HN":"MuV HN","Ebola_GP":"EBOV GP","CMV_gB":"HCMV gB","CHIKV_E1":"CHIKV E1",
"WNV_E":"WNV E","EV71_VP1":"EV-A71 VP1","RSV_F":"RSV F","RSV_G":"RSV G","Rubella_E1":"RUBV E1",
"Measles_H":"MeV H","Measles_F":"MeV F"}
nm=lambda k: NICE.get(k,k.replace("_"," "))
HI=["Measles_H","Measles_F","VZV_gE","InfluenzaA_H3_HA"]
fig=plt.figure(figsize=(7.2,5.6))
gs=fig.add_gridspec(2,2,height_ratios=[1,1],hspace=0.45,wspace=0.32)

ax=fig.add_subplot(gs[0,:])
for k,v in C.items():
    s=np.array(v["sizes"],float); b=np.array(v["baseline"],float)
    o=np.argsort(s); s,b=s[o],b[o]
    if k in HI: continue
    ax.plot(s,b,color="#CCCCCC",linewidth=0.8,zorder=2)
for k,col,ls in zip(HI,[GREEN,VERM,BLUE,INK],["-","-","-","-"]):
    v=C[k]; s=np.array(v["sizes"],float); b=np.array(v["baseline"],float)
    o=np.argsort(s); s,b=s[o],b[o]
    ax.plot(s,b,color=col,linewidth=1.8,linestyle=ls,marker="o",markersize=3.2,
            markeredgecolor="white",markeredgewidth=0.5,label=nm(k),zorder=4)
ax.set_xscale("log"); ax.set_xlabel("sequences used (log scale)")
ax.set_ylabel("tie-breaking baseline RBO")
ax.set_ylim(-0.03,1.03); ax.grid(color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)
ax.legend(loc="upper left",fontsize=7,ncol=4,handlelength=1.4,columnspacing=1.2,
          bbox_to_anchor=(0.0,1.17))
ax.text(0.985,0.06,"grey: the other 27 antigens",transform=ax.transAxes,ha="right",
        fontsize=6.5,color=MUTED)
ax.set_title("a",loc="left",fontweight="bold",fontsize=10,pad=16)

ax=fig.add_subplot(gs[1,0])
sat=np.array([G[k]["saturation"] for k in G]); base=np.array([G[k]["baseline_rbo"] for k in G])
ax.scatter(sat,base,s=24,facecolor=BLUE,edgecolor="white",linewidth=0.5,zorder=3)
for k in HI:
    offs={"Measles_H":(-8,-13),"Measles_F":(8,-4),"VZV_gE":(10,6),"InfluenzaA_H3_HA":(-10,-14)}
    ha={"Measles_H":"right","Measles_F":"left","VZV_gE":"left","InfluenzaA_H3_HA":"right"}
    ax.annotate(nm(k),(G[k]["saturation"],G[k]["baseline_rbo"]),xytext=offs[k],ha=ha[k],
                textcoords="offset points",fontsize=6.5,color=INK,
                arrowprops=dict(arrowstyle="-",linewidth=0.4,color=MUTED))
ax.set_xlabel("distinct scores as a fraction of windows")
ax.set_ylabel("tie-breaking baseline RBO")
ax.set_xlim(-0.03,1.03); ax.set_ylim(-0.03,1.05)
ax.grid(color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)
ax.text(0.97,0.08,"at these sample sizes the attainable\nscore grid exceeds the window count\nfor all 31, so ties are not forced by it",
        transform=ax.transAxes,fontsize=6.2,va="bottom",ha="right",color=MUTED)
ax.set_title("b",loc="left",fontweight="bold",fontsize=10)

ax=fig.add_subplot(gs[1,1])
BA=["VZV_gE","SARSCoV2_S","Measles_F","RSV_F","Measles_H","InfluenzaA_H3_HA"]
cols=[BLUE,"#56B4E9",VERM,"#E69F00",GREEN,INK]
for k,col in zip(BA,cols):
    sc=C[k].get("sampling_curve")
    if not sc: continue
    s=np.array(sc["sizes"],float); g=np.array(sc["sampling_gap"],float)
    o=np.argsort(s)
    ax.plot(s[o],g[o],color=col,linewidth=1.5,marker="s",markersize=3.2,
            markeredgecolor="white",markeredgewidth=0.5,label=nm(k),zorder=3)
ax.set_xscale("log"); ax.set_xlabel("sequences used (log scale)")
ax.set_ylabel("sampling term")
ax.set_ylim(-0.02,0.30); ax.grid(color="#EEEEEE",linewidth=0.6,zorder=0); ax.set_axisbelow(True)
ax.legend(loc="upper left",fontsize=6.3,ncol=2,handlelength=1.2,columnspacing=0.9)
ax.set_title("c",loc="left",fontweight="bold",fontsize=10)
fig.savefig("figures/Figure4_sample_size.png",bbox_inches="tight")
fig.savefig("figures/Figure4_sample_size.pdf",bbox_inches="tight")
print("ok")
