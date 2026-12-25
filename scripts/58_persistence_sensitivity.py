"""Does the conclusion depend on the persistence parameter of the measure?

Rank-biased overlap is top-weighted by a geometric distribution with a
persistence parameter p, and the value used throughout is 0.95, chosen so that
the expected evaluation depth of 1/(1-p) equals the tier depth of 20. Recent
work on parameter selection for rank-biased measurement notes that p controls
a trade-off between weight at the top and sensitivity at depth, so a result
reported at one p should be shown to survive others. The tie-breaking baseline
is recomputed here at p of 0.90, 0.95 and 0.98, which place the expected depth
at 10, 20 and 50 windows, and the operating threshold is rederived at each.
"""
import numpy as np, json, sys, glob, os, gzip, importlib.util
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
spec=importlib.util.spec_from_file_location("rbo28","scripts/28_rbo_tieaware.py")
m28=importlib.util.module_from_spec(spec); spec.loader.exec_module(m28)
rbo_expected=m28.rbo_expected
_lines=open("scripts/35_multiscore.py").read().split("\n")
ns={"__name__":"ms"}; sys.argv=["x","data/panel","results","out.json","400"]
exec(compile("\n".join(_lines[:150]),"ms","exec"),ns)
ns["BL"]=np.load("results/blosum62_submatrix.npy")
pos_values=ns["pos_values"]; canon=ns["canon"]
D=os.environ.get("DEPOSIT_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # deposit path repair, AUDIT.md defect 21
BG=np.array(json.load(open(D+"/results/panel_background.json"))["frequencies"],dtype=np.float64)
M=json.load(open("results/multiscore.json"))
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
SC=["modal","shannon","relent","jsd","blosum"]; W=9
PS=[0.90,0.95,0.98]; HI,CONF=0.8,0.95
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
base={p:[] for p in PS}; frac=[]
rows=[]
for a in ags:
    C=counts_for(a); V=pos_values(C,BG)
    for s in SC:
        v=canon(winsum(V[s].astype(np.float64),W)).astype(np.int64).astype(float)
        df=M[a]["scores"][s]["window_%d"%W]["distinct_score_fraction"]
        frac.append(df)
        r={"antigen":a,"score":s,"distinct_score_fraction":df}
        for p in PS:
            b=float(rbo_expected(v,v,p=p,max_depth=800))
            base[p].append(b); r["baseline_p%.2f"%p]=round(b,4)
        rows.append(r)
frac=np.array(frac)
GRID=np.round(np.arange(0,1.001,0.005),3)
print("%-8s %10s %10s %10s %12s"%("p","exp depth","median","minimum","threshold"))
summary={}
for p in PS:
    b=np.array(base[p]); thr=float("nan")
    for t in GRID:
        mk=frac>=t
        if mk.sum()>=5 and (b[mk]>=HI).mean()>=CONF: thr=float(t); break
    summary["p%.2f"%p]={"expected_depth":round(1/(1-p),1),"baseline_median":round(float(np.median(b)),4),
        "baseline_min":round(float(b.min()),4),"threshold":thr,
        "n_below_threshold":int((frac<thr).sum()) if thr==thr else None}
    print("%-8.2f %10.1f %10.4f %10.4f %12.3f"%(p,1/(1-p),np.median(b),b.min(),thr))
print()
print("Conclusion holds at every p tested:" if len({summary[k]["threshold"]<1 for k in summary})==1 else "check")
for k,v in summary.items():
    print("  %s expected depth %4.1f, threshold %.3f, %d of %d combinations below it"%(
          k,v["expected_depth"],v["threshold"],v["n_below_threshold"],len(frac)))
json.dump({"width":W,"persistences":PS,"tier_depth_matched_by_p":0.95,
 "n_combinations":len(rows),"summary":summary,"rows":rows},
 open("results/persistence_sensitivity.json","w"),indent=2)
print("\nwritten results/persistence_sensitivity.json")
