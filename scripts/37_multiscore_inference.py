"""Cluster-aware inference for the multi-score comparison.

Two questions. First, is within-score reproducibility systematically higher
than between-score agreement, or is the gap an artifact of which antigens
happen to be in the panel? Second, does score resolution still predict the
degeneracy term within each score, which is the mechanism claim.

Inference follows the convention adopted on 20 November 2026: the antigen is
the unit, the virus family is the cluster, uncertainty comes from a bootstrap
over the 14 families, and Holm correction is applied across the prespecified
family of tests.
"""
import numpy as np, json, hashlib, itertools, statistics as st
from scipy.stats import kendalltau
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
MASTER=42; B=10000; ALPHA=0.05; SESOI=0.2
SC=["modal","shannon","relent","jsd","blosum"]
M=json.load(open("results/multiscore.json"))
A=json.load(open("results/between_score_agreement.json"))
TX=json.load(open("results/virus_family_taxonomy.json"))
ags=sorted(k for k,v in M.items() if not v.get("excluded"))
fam={a:TX[a]["family"] for a in ags}; fams=sorted(set(fam.values()))
members={f:[a for a in ags if fam[a]==f] for f in fams}
def seed_for(*q):
    h=hashlib.sha256(("|".join(str(x) for x in (MASTER,)+q)).encode()).digest()
    return int.from_bytes(h[:8],"big")
def clusterboot(stat, tag, nboot=B):
    rng=np.random.default_rng(seed_for(tag))
    out=np.empty(nboot)
    for b in range(nboot):
        pick=rng.integers(0,len(fams),len(fams))
        sel=[a for j in pick for a in members[fams[j]]]
        out[b]=stat(sel)
    out=out[np.isfinite(out)]
    lo,hi=np.percentile(out,[2.5,97.5]); l90,h90=np.percentile(out,[5,95])
    p=2*min((out<=0).mean(),(out>=0).mean()); p=min(1.0,max(p,1.0/len(out)))
    return {"ci95":[round(float(lo),4),round(float(hi),4)],
            "ci90":[round(float(l90),4),round(float(h90),4)],
            "p_raw":float(p),"n_finite":int(len(out))}

res={"design":{"unit":"antigen","clusters":"virus family","n_families":len(fams),
     "n_antigens":len(ags),"bootstrap":B,"sesoi":SESOI},"tests":{}}
raw=[]

# Q1: within minus between, per antigen, both widths
print("Q1. Within-score reproducibility minus between-score agreement\n")
print("%-6s %10s %10s %10s %20s %10s"%("width","median within","median between","median gap","95% CI on gap","p_raw"))
for w in (9,15):
    wi={a:st.median([M[a]["scores"][s]["window_%d"%w]["rbo_bootstrap_mean"] for s in SC]) for a in ags}
    be={a:st.median([A[a]["window_%d"%w]["%s|%s"%(p,q)]["rbo"] for p,q in itertools.combinations(SC,2)]) for a in ags}
    gap={a:wi[a]-be[a] for a in ags}
    stat=lambda sel: float(np.median([gap[a] for a in sel]))
    cb=clusterboot(stat,"gap_w%d"%w)
    k="Q1_w%d"%w
    res["tests"][k]={"question":"median within-score RBO minus median between-score RBO",
      "width":w,"point":round(float(np.median(list(gap.values()))),4),
      "median_within":round(float(np.median(list(wi.values()))),4),
      "median_between":round(float(np.median(list(be.values()))),4),
      "n_antigens_positive":int(sum(1 for a in ags if gap[a]>0)),**cb}
    raw.append((k,cb["p_raw"]))
    print("%-6d %10.3f %10.3f %10.3f %20s %10.2g"%(w,res["tests"][k]["median_within"],
      res["tests"][k]["median_between"],res["tests"][k]["point"],str(cb["ci95"]),cb["p_raw"]))

# Q2: within-family vs across-family score pairs
print("\nQ2. Score pairs within a conceptual family against pairs across families")
WF=[("modal","shannon"),("relent","jsd")]
for w in (9,15):
    def stat(sel,w=w):
        a1=[A[a]["window_%d"%w]["%s|%s"%(p,q)]["rbo"] for a in sel for p,q in WF]
        a2=[A[a]["window_%d"%w]["%s|%s"%(p,q)]["rbo"] for a in sel
            for p,q in itertools.combinations(SC,2) if (p,q) not in WF]
        return float(np.median(a1)-np.median(a2))
    cb=clusterboot(stat,"fam_w%d"%w); k="Q2_w%d"%w
    pt=stat(ags)
    res["tests"][k]={"question":"median RBO of within-family score pairs minus across-family pairs",
      "width":w,"point":round(pt,4),**cb}
    raw.append((k,cb["p_raw"]))
    print("  width %d: difference %.3f, 95%% CI %s, p %.2g"%(w,pt,cb["ci95"],cb["p_raw"]))

# Q3: does score resolution still predict the degeneracy term, within each score
print("\nQ3. Distinct score fraction against the degeneracy term, within each score")
print("%-9s %-5s %8s %20s %10s"%("score","width","tau_b","95% CI (cluster)","p_raw"))
for sc in SC:
    for w in (9,15):
        xs={a:M[a]["scores"][sc]["window_%d"%w]["distinct_score_fraction"] for a in ags}
        ys={a:M[a]["scores"][sc]["window_%d"%w]["degeneracy_gap"] for a in ags}
        def stat(sel,xs=xs,ys=ys):
            return float(kendalltau([xs[a] for a in sel],[ys[a] for a in sel]).statistic)
        t0=stat(ags); cb=clusterboot(stat,"q3_%s_%d"%(sc,w))
        k="Q3_%s_w%d"%(sc,w)
        res["tests"][k]={"question":"distinct score fraction vs degeneracy term","score":sc,
          "width":w,"tau_b":round(t0,4) if np.isfinite(t0) else None,**cb}
        raw.append((k,cb["p_raw"]))
        print("%-9s %-5d %8s %20s %10.2g"%(sc,w,("%.3f"%t0) if np.isfinite(t0) else "undef",str(cb["ci95"]),cb["p_raw"]))

# Holm across everything prespecified
order=sorted(raw,key=lambda t:t[1]); m=len(order); prev=0.0
print("\nHolm across %d prespecified tests"%m)
for i,(k,p) in enumerate(order):
    ph=min(1.0,max(prev,(m-i)*p)); prev=ph
    res["tests"][k]["p_holm"]=float(ph); res["tests"][k]["reject"]=bool(ph<ALPHA)
    if i<6 or ph>=ALPHA:
        print("  %-16s p_raw %8.2g  p_holm %8.2g  %s"%(k,p,ph,"reject" if ph<ALPHA else "NOT rejected"))
json.dump(res,open("results/multiscore_inference.json","w"),indent=2)
print("\nwritten results/multiscore_inference.json")
