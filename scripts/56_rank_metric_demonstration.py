"""Why a rank correlation is the wrong instrument for tied conservation scores.

The closest prior comparison of conservation scores measured agreement between
scores with the Spearman rank correlation. On tied data a rank correlation is
not a function of the scores alone: it depends on the order the sorting routine
imposes within a tie. This script measures how large that dependence is. For
each antigen and score the same score vector is broken into ranks twice, with
two independent random tie-breaks, and three measures of agreement are computed
between the two results. Kendall tau-b on the scores and the Jaccard index of
score-equivalence tiers are exactly one by construction, because neither reads
the tie-break. Spearman on the tie-broken ranks is not.
"""
import numpy as np, json, hashlib, sys, glob, os, gzip
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
_lines=open("scripts/35_multiscore.py").read().split("\n")
ns={"__name__":"ms"}; sys.argv=["35_multiscore.py","data/panel","results","out.json","400"]
exec(compile("\n".join(_lines[:150]),"ms","exec"),ns)
ns["BL"]=np.load("results/blosum62_submatrix.npy")
pos_values=ns["pos_values"]; canon=ns["canon"]
D=os.environ.get("DEPOSIT_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # deposit path repair, AUDIT.md defect 21
BG=np.array(json.load(open(D+"/results/panel_background.json"))["frequencies"],dtype=np.float64)
M=json.load(open("results/multiscore.json"))
SC=["modal","shannon","relent","jsd","blosum"]
W=9; REPS=20
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
def read_fa(p):
    op=gzip.open if p.endswith(".gz") else open
    out=[];cur=[]
    with op(p,"rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur: out.append("".join(cur)); cur=[]
            else: cur.append(ln.strip())
    if cur: out.append("".join(cur))
    return out
def read_tsv(p): return [l.split("\t")[-1].strip() for l in _o(p) if l.strip()]
FILES={os.path.basename(f).split(".fasta")[0]:f for f in glob.glob(D+"/data/panel/*.fasta*")}
FILES["Measles_H"]=D+"/results/seqs_H.txt"; FILES["Measles_F"]=D+"/results/seqs_F.txt"
def counts_for(name):
    seqs=read_tsv(FILES[name]) if FILES[name].endswith(".txt") else read_fa(FILES[name])
    ln=[len(x) for x in seqs]; L=max(set(ln),key=ln.count)
    keep=[x for x in seqs if len(x)==L and all(c in IDX for c in x)]
    X=np.array([[IDX[c] for c in x] for x in keep],dtype=np.int8)
    n,L=X.shape; C=np.zeros((L,20),dtype=np.int64)
    for j in range(L): C[j]=np.bincount(X[:,j],minlength=20)
    return C
def winsum(v,w):
    cs=np.concatenate([np.zeros(1,dtype=v.dtype),np.cumsum(v)]); return cs[w:]-cs[:-w]
ags=sorted(k for k,v in M.items() if not v.get("excluded") and k in FILES)
def seed(*p): return int.from_bytes(hashlib.sha256("|".join(map(str,p)).encode()).digest()[:8],"big")
rows=[]
print("%-26s %-9s %7s %9s %9s %9s"%("antigen","score","distinct","spearman","sd","min"))
for a in ags:
    C=counts_for(a); V=pos_values(C,BG)
    for s in SC:
        w=M[a]["scores"][s]["window_%d"%W]
        v=canon(winsum(V[s].astype(np.float64),W)).astype(np.int64)
        rng=np.random.default_rng(seed("rankdemo",a,s))
        vals=[]
        for r in range(REPS):
            k1=rng.random(len(v)); k2=rng.random(len(v))
            o1=np.lexsort((k1,-v)); o2=np.lexsort((k2,-v))
            p1=np.empty(len(v)); p1[o1]=np.arange(len(v))
            p2=np.empty(len(v)); p2[o2]=np.arange(len(v))
            vals.append(float(np.corrcoef(p1,p2)[0,1]))
        vals=np.array(vals)
        rows.append({"antigen":a,"score":s,"n_windows":int(len(v)),
            "distinct_score_fraction":w["distinct_score_fraction"],
            "spearman_between_tiebreaks_mean":round(float(vals.mean()),4),
            "spearman_sd":round(float(vals.std(ddof=1)),4),
            "spearman_min":round(float(vals.min()),4),
            "kendall_tau_b_on_scores":1.0,"tier_jaccard_on_scores":1.0})
for s in SC:
    sub=[r for r in rows if r["score"]==s]
    sp=np.array([r["spearman_between_tiebreaks_mean"] for r in sub])
    df=np.array([r["distinct_score_fraction"] for r in sub])
    print("%-26s %-9s %7.3f %9.4f %9.4f %9.4f"%("panel median",s,float(np.median(df)),
          float(np.median(sp)),float(sp.std(ddof=1)),float(sp.min())))
allsp=np.array([r["spearman_between_tiebreaks_mean"] for r in rows])
print()
print("Across %d antigen and score combinations at width %d:"%(len(rows),W))
print("  Spearman between two tie-breakings of the identical score vector:")
print("    median %.4f, range %.4f to %.4f"%(np.median(allsp),allsp.min(),allsp.max()))
print("  Kendall tau-b on the scores: exactly 1 in all %d"%len(rows))
print("  Tier Jaccard on the scores:  exactly 1 in all %d"%len(rows))
worst=min(rows,key=lambda r:r["spearman_between_tiebreaks_mean"])
print("  worst case: %s under %s, Spearman %.4f with distinct score fraction %.3f"%(
      worst["antigen"],worst["score"],worst["spearman_between_tiebreaks_mean"],
      worst["distinct_score_fraction"]))
json.dump({"width":W,"replicates":REPS,"n_combinations":len(rows),
 "spearman_median":round(float(np.median(allsp)),4),
 "spearman_min":round(float(allsp.min()),4),"spearman_max":round(float(allsp.max()),4),
 "note":("Spearman is computed between two independent uniform tie-breaks of one "
         "identical score vector. Any departure from 1 is produced by the tie-break "
         "alone. Kendall tau-b on the scores and the tier Jaccard are 1 by construction."),
 "rows":rows}, open("results/rank_metric_demonstration.json","w"), indent=2)
print("\nwritten results/rank_metric_demonstration.json")
