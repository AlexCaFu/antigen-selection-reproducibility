"""The ten pairwise score comparisons under the project's inference convention.

The antigens are not independent: they fall into virus families, and several
families contribute more than one antigen. The convention used everywhere else
in this analysis is a bootstrap over families, a two-sided p by inversion of
the bootstrap distribution, and Holm correction across the prespecified family
of tests. That convention is applied here, and a Wilcoxon signed-rank test
treating the antigens as independent is reported beside it for contrast.
"""
import json, itertools, numpy as np, hashlib
from scipy.stats import wilcoxon
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
D=json.load(open("results/epitope_recovery_null.json"))
TX=json.load(open("results/virus_family_taxonomy.json"))
SC=["modal","shannon","relent","jsd","blosum"]
ags=[k for k,v in D.items() if v.get("included")]
fam={a:TX[a]["family"] for a in ags}; fams=sorted(set(fam.values()))
members={f:[a for a in ags if fam[a]==f] for f in fams}
print("antigens %d in %d families"%(len(ags),len(fams)))
for f in fams: print("   %-22s %d" % (f,len(members[f])))
Z={s:{a:D[a]["scores"][s]["z"] for a in ags} for s in SC}
B=10000
def seed(*p): return int.from_bytes(hashlib.sha256("|".join(map(str,p)).encode()).digest()[:8],"big")
rows=[]
for a,b in itertools.combinations(SC,2):
    d={ag:Z[a][ag]-Z[b][ag] for ag in ags}
    point=float(np.median([d[ag] for ag in ags]))
    rng=np.random.default_rng(seed("epi",a,b))
    bs=np.empty(B)
    for i in range(B):
        sel=[x for j in rng.integers(0,len(fams),len(fams)) for x in members[fams[j]]]
        bs[i]=np.median([d[x] for x in sel])
    # two-sided p by inversion: the smallest alpha at which the interval excludes zero
    pr=float(min((bs<=0).mean(),(bs>=0).mean())*2); pr=min(1.0,max(pr,1.0/B))
    lo,hi=float(np.percentile(bs,2.5)),float(np.percentile(bs,97.5))
    st,pw=wilcoxon([d[x] for x in ags],alternative="two-sided",zero_method="wilcox")
    rows.append({"pair":"%s|%s"%(a,b),"median_difference":round(point,4),
                 "ci95_family_bootstrap":[round(lo,4),round(hi,4)],
                 "p_family_bootstrap":round(pr,5),
                 "p_wilcoxon_antigens_independent":round(float(pw),5)})
m=len(rows)
for key,tag in (("p_family_bootstrap","holm_family"),("p_wilcoxon_antigens_independent","holm_wilcoxon")):
    order=sorted(range(m),key=lambda i:rows[i][key]); prev=0.0
    for rank,i in enumerate(order):
        adj=min(1.0,(m-rank)*rows[i][key]); adj=max(adj,prev); prev=adj
        rows[i][tag]=round(float(adj),5); rows[i][tag+"_survives"]=bool(adj<0.05)
rows.sort(key=lambda r:r["p_family_bootstrap"])
print("\n%-18s %9s %18s %9s %9s %6s"%("pair","median d","95% CI (family)","p family","Holm","surv"))
for r in rows:
    print("%-18s %9.3f  [%6.3f,%6.3f] %9.4f %9.4f %6s"%(r["pair"],r["median_difference"],
      r["ci95_family_bootstrap"][0],r["ci95_family_bootstrap"][1],
      r["p_family_bootstrap"],r["holm_family"],"yes" if r["holm_family_survives"] else "no"))
nf=sum(r["holm_family_survives"] for r in rows)
nw=sum(r["holm_wilcoxon_survives"] for r in rows)
nb=sum(r["holm_family_survives"] and "blosum" in r["pair"] for r in rows)
print("\nsurviving Holm, family bootstrap: %d of 10 (%d involve BLOSUM62)"%(nf,nb))
print("surviving Holm, antigens treated as independent: %d of 10"%nw)
json.dump({"n_antigens":len(ags),"n_families":len(fams),"bootstrap":B,
 "convention":"family cluster bootstrap, two-sided p by inversion, Holm across 10",
 "n_surviving_family":nf,"n_surviving_family_involving_blosum":nb,
 "n_surviving_if_independent":nw,"comparisons":rows},
 open("results/epitope_pairwise_cluster.json","w"),indent=2)
print("written results/epitope_pairwise_cluster.json")
