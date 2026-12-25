"""Figure 6 from the mapping audit, replacing the figure drawn from the withdrawn analysis.

46_figure6_epitope.py reads results/epitope_recovery_null.json, which is the
superseded consensus-mapping analysis, and prints its medians on the figure. Two
independent reviewers found that the figure embedded in the submitted document
therefore showed the positive result the text withdraws. This script draws the
four variants from results/epitope_mapping_audit.json instead.
"""
import json, statistics as st, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE="#0072B2"; VERM="#D55E00"; GREEN="#009E73"; ORANGE="#E69F00"; SKY="#56B4E9"
INK="#222222"; MUTED="#777777"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":0.6,
 "axes.edgecolor":"#999999","xtick.color":MUTED,"ytick.color":MUTED,"axes.labelcolor":INK,
 "text.color":INK,"legend.frameon":False,"savefig.dpi":400})

D=json.load(open("results/epitope_mapping_audit.json"))
SC=["modal","shannon","relent","jsd","blosum"]
LAB={"modal":"modal\nfrequency","shannon":"Shannon","relent":"relative\nentropy",
     "jsd":"JSD","blosum":"BLOSUM62"}
VAR=[("consensus_all","consensus mapping,\nall records"),
     ("consensus_pos","consensus mapping,\npositive assay"),
     ("observed_all","observed-sequence\nmapping, all records"),
     ("observed_pos","observed-sequence\nmapping, positive assay")]
VCOL={"consensus_all":MUTED,"consensus_pos":ORANGE,"observed_all":BLUE,"observed_pos":GREEN}

fig=plt.figure(figsize=(7.2,8.2))
gs=fig.add_gridspec(2,1,height_ratios=[1.0,1.25],hspace=0.62)

# (a) coverage under the two mapping rules, showing how many saturate
ax=fig.add_subplot(gs[0])
ags=sorted(D, key=lambda k: -D[k]["variants"].get("consensus_all",{}).get("fraction_covered",0))
xs=range(len(ags))
ax.plot(xs,[D[k]["variants"].get("consensus_all",{}).get("fraction_covered",float("nan")) for k in ags],
        "o",ms=3.2,color=MUTED,label="consensus mapping")
ax.plot(xs,[D[k]["variants"].get("observed_all",{}).get("fraction_covered",float("nan")) for k in ags],
        "o",ms=3.2,color=BLUE,label="observed-sequence mapping")
ax.axhline(1.0,lw=0.6,ls=":",color="#BBBBBB")
ax.set_ylabel("fraction of the reference covered\nby a mapped record")
ax.set_xticks(list(xs)); ax.set_xticklabels([a.replace("_"," ") for a in ags],rotation=90,fontsize=5.4)
ax.set_ylim(-0.03,1.06); ax.legend(loc="lower left",fontsize=7)
nsat=sum(1 for k in ags if D[k]["variants"].get("observed_all",{}).get("fraction_covered",0)>=1.0)
ax.text(0.99,0.06,"removing the conservation filter saturates coverage:\n%d of %d antigens reach 1.000"%(nsat,len(ags)),
        transform=ax.transAxes,ha="right",va="bottom",fontsize=6.6,color=INK)
ax.set_title("(a) coverage depends on the mapping rule",loc="left",fontsize=8.5,color=INK)

# (b) recovery per score, one point per testable antigen, by variant
ax=fig.add_subplot(gs[1])
W=0.19
for vi,(vk,vlab) in enumerate(VAR):
    for si,sc in enumerate(SC):
        inc=[a for a in D if vk in D[a]["variants"] and D[a]["variants"][vk].get("included")]
        ys=[D[a]["variants"][vk]["scores"][sc] for a in inc if sc in D[a]["variants"][vk]["scores"]]
        if not ys: continue
        x=si+(vi-1.5)*W
        ax.plot([x]*len(ys),ys,"o",ms=2.6,alpha=0.55,color=VCOL[vk],mew=0)
        ax.plot([x-W*0.42,x+W*0.42],[st.median(ys)]*2,"-",lw=1.5,color=VCOL[vk])
        if si==0: ax.plot([],[],"o",ms=4,color=VCOL[vk],label="%s (n=%d)"%(vlab.replace("\n"," "),len(inc)))
ax.axhline(1.96,lw=0.7,ls="--",color=VERM)
ax.axhline(0,lw=0.6,color="#CCCCCC")
_ntests=sum(1 for vk,_ in VAR for sc in SC for a in D
            if vk in D[a]["variants"] and D[a]["variants"][vk].get("included")
            and sc in D[a]["variants"][vk]["scores"])
ax.text(4.46,1.99,"1.96, uncorrected across %d tests"%_ntests,fontsize=6.2,color=VERM,ha="right",va="bottom")
ax.set_xticks(range(len(SC))); ax.set_xticklabels([LAB[s] for s in SC])
ax.set_ylabel("recovery above the circular-shift null\n(null standard deviations)")
ax.legend(loc="upper right",fontsize=6.4,ncol=1)
ax.set_title("(b) recovery, one point per testable antigen, bars are medians",loc="left",fontsize=8.5,color=INK)

fig.savefig("figures/Figure6_epitope_recovery.png",bbox_inches="tight")
fig.savefig("figures/Figure6_epitope_recovery.pdf",bbox_inches="tight")
print("written figures/Figure6_epitope_recovery.png and .pdf")
for vk,_ in VAR:
    inc=[a for a in D if vk in D[a]["variants"] and D[a]["variants"][vk].get("included")]
    print("  %-16s n=%2d  medians %s" % (vk,len(inc),
      " ".join("%.2f"%st.median([D[a]["variants"][vk]["scores"][s] for a in inc]) for s in SC)))
