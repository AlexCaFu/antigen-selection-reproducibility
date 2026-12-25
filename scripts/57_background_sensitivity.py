"""Does the background distribution decide which windows the score selects?

Relative entropy and Jensen-Shannon divergence are computed against a
background amino acid composition, and the panel background used here is one
defensible choice among several. A recent preprint reports that varying the
comparator set alone moves a position's conservation call, so the choice is
worth testing rather than assuming. A uniform background is not an independent choice: relative entropy against
it equals log 20 minus the position entropy, an affine decreasing function of
the entropy score, so it reproduces the Shannon ordering and tells us only what
the between-score comparison already reports. That identity is verified here
and then set aside. The genuine alternative tested is the antigen's own
composition, and the resulting orderings are compared against those from the
panel background with the tie-aware measures used elsewhere.
"""
import numpy as np, json, sys, glob, os, gzip
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
_lines=open("scripts/35_multiscore.py").read().split("\n")
ns={"__name__":"ms"}; sys.argv=["35_multiscore.py","data/panel","results","out.json","400"]
exec(compile("\n".join(_lines[:150]),"ms","exec"),ns)
ns["BL"]=np.load("results/blosum62_submatrix.npy")
pos_values=ns["pos_values"]; canon=ns["canon"]; rbo=ns["rbo"]
D=os.environ.get("DEPOSIT_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # deposit path repair, AUDIT.md defect 21
BG_PANEL=np.array(json.load(open(D+"/results/panel_background.json"))["frequencies"],dtype=np.float64)
M=json.load(open("results/multiscore.json"))
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
K=20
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
def tier(v,k=K):
    thr=np.sort(v)[::-1][k-1]; return set(np.flatnonzero(v>=thr).tolist())
def jac(a,b): return len(a&b)/len(a|b)
UNIF=np.full(20,1.0/20)
IDENT=[]
ags=sorted(k for k,v in M.items() if not v.get("excluded") and k in FILES)
out={}
print("%-26s %-7s %-3s %10s %10s"%("antigen","score","w","tier J","RBO"))
agg={}
for a in ags:
    C=counts_for(a)
    own=C.sum(axis=0).astype(np.float64); own=own/own.sum()
    V={"panel":pos_values(C,BG_PANEL),"uniform":pos_values(C,UNIF),"own":pos_values(C,own)}
    # verify the identity before relying on the comparison that follows
    ru=V["uniform"]["relent"].astype(np.float64); sh=V["uniform"]["shannon"].astype(np.float64)
    if abs(float(np.corrcoef(ru,sh)[0,1])-1.0)>1e-9:
        raise SystemExit("uniform background identity failed for %s"%a)
    IDENT.append(a)
    for s in ("relent","jsd"):
        for W in (9,15):
            base=canon(winsum(V["panel"][s].astype(np.float64),W)).astype(np.int64)
            tb=tier(base)
            row={}
            for alt in ("own",):
                v=canon(winsum(V[alt][s].astype(np.float64),W)).astype(np.int64)
                row[alt]={"tier_jaccard":round(jac(tb,tier(v)),4),
                          "rbo":round(float(rbo(base.astype(float),v.astype(float))),4)}
            out["%s|%s|w%d"%(a,s,W)]=row
            agg.setdefault((s,W),[]).append((row["own"]["tier_jaccard"],row["own"]["rbo"]))
for (s,W),v in sorted(agg.items()):
    arr=np.array(v)
    print("%-26s %-7s %-3d %10.4f %10.4f"%("panel median",s,W,np.median(arr[:,0]),np.median(arr[:,1])))
allv=np.array([x for v in agg.values() for x in v])
print()
print("Uniform-background identity verified on all %d antigens: relative entropy against"%len(IDENT))
print("a uniform background correlates with the Shannon score at 1.0000000000, so it is")
print("the entropy ordering and is not reported as a background variant.")
print()
print("Antigen's own composition as background, %d antigen, score and width combinations:"%len(allv))
print("  tier Jaccard against the panel background: median %.4f, range %.4f to %.4f"%(
      np.median(allv[:,0]),allv[:,0].min(),allv[:,0].max()))
print("  RBO against the panel background:          median %.4f, range %.4f to %.4f"%(
      np.median(allv[:,1]),allv[:,1].min(),allv[:,1].max()))
json.dump({"backgrounds_compared":["panel composition (used throughout)","antigen's own composition"],
 "uniform_background":"not an independent choice: relative entropy against a uniform background is an affine decreasing function of the position entropy and reproduces the Shannon ordering; verified at correlation 1.0000000000 on every antigen",
 "tier_depth":K,"n_combinations":int(len(allv)),"n_antigens_identity_verified":len(IDENT),
 "own_tier_jaccard_median":round(float(np.median(allv[:,0])),4),
 "own_tier_jaccard_min":round(float(allv[:,0].min()),4),
 "own_tier_jaccard_max":round(float(allv[:,0].max()),4),
 "own_rbo_median":round(float(np.median(allv[:,1])),4),
 "own_rbo_min":round(float(allv[:,1].min()),4),
 "own_rbo_max":round(float(allv[:,1].max()),4),
 "per_combination":out}, open("results/background_sensitivity.json","w"), indent=2)
print("\nwritten results/background_sensitivity.json")
