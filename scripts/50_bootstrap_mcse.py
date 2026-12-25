"""Monte Carlo standard error of the reported bootstrap means.

The per-antigen bootstrap quantities in the manuscript were computed from 400
resamples for the five-score analysis and 1,000 for the exact panel analysis,
and were reported to three or four decimal places with no statement of their
Monte Carlo error. This script measures that error directly as the standard
deviation of the per-replicate values divided by the square root of the number
of replicates, and recomputes the measles quantities of Table 3 at a resample
count high enough for the third decimal to be stable.
"""
import numpy as np, json, hashlib, sys, time
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
_lines=open("scripts/35_multiscore.py").read().split("\n")
# Split on the panel driver itself rather than on a fixed line number. A fixed
# slice silently truncated boot_counts before its return once the file grew, so
# the function returned None and this script failed. See AUDIT.md defect 27.
_cut=[i for i,l in enumerate(_lines) if l.startswith("T=[(")]
if not _cut:
    raise SystemExit("could not locate the panel driver in 35_multiscore.py")
_head="\n".join(_lines[:_cut[0]])      # everything above the panel driver
ns={"__name__":"ms"}; sys.argv=["35_multiscore.py","data/panel","results","out.json","400"]
exec(compile(_head,"ms","exec"),ns)
pos_values=ns["pos_values"]; canon=ns["canon"]; rbo=ns["rbo"]; boot_counts=ns["boot_counts"]
seed_for=ns["seed_for"]
print("available:", [k for k in ("pos_values","canon","rbo","boot_counts") if k in ns])
BG=np.array(json.load(open("results/panel_background.json"))["frequencies"],dtype=np.float64)
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
def load(p):
    s=[l.split("\t")[-1].strip() for l in _o(p) if l.strip()]
    ln=[len(x) for x in s]; L=max(set(ln),key=ln.count)
    k=[x for x in s if len(x)==L and all(c in IDX for c in x)]
    return np.array([[IDX[c] for c in x] for x in k],dtype=np.int8)
def counts(X):
    n,L=X.shape; c=np.zeros((L,20),dtype=np.int64)
    for j in range(L): c[j]=np.bincount(X[:,j],minlength=20)
    return c
def winmean(v,w):
    cs=np.concatenate([np.zeros(1,dtype=v.dtype),np.cumsum(v)]); return (cs[w:]-cs[:-w])
CASES=[("MeV H","results/seqs_H.txt"),
       ("MeV F","results/seqs_F.txt")]
BIG=3000
res={}
print("\n%-7s %-9s %-3s %8s %9s %9s %9s"%("antigen","score","w","B=400","mcse400","B=3000","mcse3000"),flush=True)
for name,path in CASES:
    X=load(path); C=counts(X); n=X.shape[0]
    V=pos_values(C,BG)
    for si,s in enumerate(["modal","shannon","relent","jsd","blosum"]):
        t0=time.time()
        for w in (9,15):
            N0=canon(winmean(V[s].astype(np.float64),w))
            for B in (400,BIG):
                rng=np.random.default_rng(seed_for(name,s,"mcse",B))
                BC=boot_counts(X,rng,B)
                vals=np.empty(B)
                for i in range(B):
                    Vi=pos_values(BC[i],BG)
                    Ni=canon(winmean(Vi[s].astype(np.float64),w))
                    vals[i]=rbo(N0.astype(float),Ni.astype(float))
                m=float(vals.mean()); se=float(vals.std(ddof=1)/np.sqrt(B))
                res.setdefault("%s|%s|w%d"%(name,s,w),{})["B%d"%B]={"mean":round(m,4),"mcse":round(se,5)}
            r=res["%s|%s|w%d"%(name,s,w)]
            print("%-7s %-9s %-3d %8.4f %9.5f %9.4f %9.5f"%(name,s,w,
                  r["B400"]["mean"],r["B400"]["mcse"],r["B%d"%BIG]["mean"],r["B%d"%BIG]["mcse"]),flush=True)
json.dump(res,open("results/bootstrap_mcse.json","w"),indent=2)
print("\nwritten results/bootstrap_mcse.json")
