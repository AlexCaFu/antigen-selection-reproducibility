"""Are the five scores monotone in conservation?

The audit of 21 November checked that every score is larger on a fully
invariant column than on a uniform one, and all five passed. That test is
weaker than it looks: it holds the comparison between the two extremes and
says nothing about columns of different composition. This script runs the
fuller test and deposits the result.

Two questions. Within a fixed dominant residue, does each score increase as
the residue's frequency rises? Across residues, can a variable column outscore
a fully invariant one?
"""
import numpy as np, json, importlib.util, sys
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
spec=importlib.util.spec_from_file_location("ms","scripts/35_multiscore.py")
sys.argv=["x","data/panel","results","results","1","0"]   # deposit path repair, AUDIT.md defect 19
MS=importlib.util.module_from_spec(spec); spec.loader.exec_module(MS)
bg=np.array(json.load(open("results/panel_background.json"))["frequencies"])
AA="ACDEFGHIKLMNPQRSTVWY"; n=100
def column(res,f):
    c=np.zeros((1,20),dtype=np.int64); i=AA.index(res); c[0,i]=f
    rest=n-f
    if rest:
        q=rest//19; r=rest-q*19; k=0
        for j in range(20):
            if j==i: continue
            c[0,j]=q+(1 if k<r else 0); k+=1
    return c
out={"within_residue_monotone":{},"cross_residue_inversions":{}}
for res in AA:
    prev=None; bad=[]
    for f in range(10,101,5):
        V=MS.pos_values(column(res,f),bg)
        row={s:float(V[s][0]) for s in MS.SCORES}
        if prev:
            for s in MS.SCORES:
                if row[s]<prev[s]-1e-12: bad.append((f,s))
        prev=row
    out["within_residue_monotone"][res]=sorted(set(s for _,s in bad))
nonmono=[r for r,v in out["within_residue_monotone"].items() if v]
print("within a fixed dominant residue, scores that are not monotone in its frequency:",
      nonmono if nonmono else "none, for all 20 residues")

# cross-residue: every invariant column against every variable column
inv={}; 
for res in AA:
    V=MS.pos_values(column(res,100),bg); inv[res]={s:float(V[s][0]) for s in MS.SCORES}
inversions={s:0 for s in MS.SCORES}; worst={s:None for s in MS.SCORES}; total=0
rng=np.random.default_rng(7)
for trial in range(4000):
    k=int(rng.integers(2,6))
    picks=rng.choice(20,k,replace=False)
    w=rng.dirichlet(np.ones(k))
    c=np.zeros((1,20),dtype=np.int64)
    cnt=np.floor(w*n).astype(int); cnt[0]+=n-cnt.sum()
    if cnt.min()<1: continue
    for j,p in zip(cnt,picks): c[0,p]=j
    V=MS.pos_values(c,bg); vv={s:float(V[s][0]) for s in MS.SCORES}
    for res in AA:
        total+=1
        for s in MS.SCORES:
            if vv[s]>inv[res][s]+1e-12:
                inversions[s]+=1
                d=vv[s]-inv[res][s]
                if worst[s] is None or d>worst[s][0]:
                    worst[s]=(d,res,vv[s],inv[res][s],[AA[p] for p in picks],cnt.tolist())
print("\nvariable column scoring above a fully invariant column, over %d comparisons"%total)
print("%-9s %12s %10s"%("score","inversions","percent"))
for s in MS.SCORES:
    print("%-9s %12d %9.2f%%"%(s,inversions[s],100*inversions[s]/total))
    out["cross_residue_inversions"][s]={"n":inversions[s],"total":total,
      "percent":round(100*inversions[s]/total,2)}
    if worst[s]:
        d,res,a,b,comp,cnt=worst[s]
        out["cross_residue_inversions"][s]["worst"]={"invariant_residue":res,
          "invariant_score":round(b,4),"variable_score":round(a,4),
          "variable_composition":comp,"variable_counts":cnt}
        print("     worst: variable column of %s scores %.4f against %.4f for a column"
              " invariant for %s"%("/".join(comp),a,b,res))
json.dump(out,open("results/score_monotonicity.json","w"),indent=2)
print("\nwritten results/score_monotonicity.json")
