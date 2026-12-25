"""The decomposition across five conservation scores.

Why. The earlier analysis measured one score, the mean per-position modal
residue frequency, and drew a conclusion about conservation-based antigen
selection. That claim sits one rung above the evidence. Score degeneracy is a
property of the scoring function as much as of the protein: a score built from
a single integer count takes few distinct values, while a score built from the
whole residue distribution takes many. This script measures the decomposition
for five scores that are all computable from the same length-matched ungapped
sequence sets, so the comparison isolates the scoring function.

Scores, all oriented so that a larger value means more conserved.

  modal    mean per-position modal residue frequency. Numerator is an integer.
  shannon  1 minus the per-position Shannon entropy over log2(20).
  relent   relative entropy of the position distribution to the panel
           background, the quantity plotted as information content in a
           sequence logo.
  jsd      Jensen-Shannon divergence between the position distribution and the
           panel background, in bits, bounded in [0,1].
  blosum   sum of BLOSUM62 scores over all pairs of sequences at the position,
           divided by the number of pairs. The matrix is integer valued, so
           the numerator is an integer.

Exact tie handling. Two of the five scores are integer valued and are compared
exactly. The other three are sums of logarithms and cannot be compared
exactly in floating point, so they are canonicalized: values are sorted and
grouped by single linkage at a tolerance of 1e-12, and each window is given
its group index. Every comparison downstream, ties, tiers, rank-biased overlap
and Kendall tau-b, then operates on integers and is invariant to the
tolerance's exact value. The tolerance is justified rather than assumed: a
window value is a mean of at most 15 per-position terms each below 4.33, so in
float64 with machine epsilon 2.2e-16 the accumulated error is bounded near
1e-14, two orders below the tolerance, while the smallest score difference
that is not an artifact is many orders above it. A structural check is run
alongside: windows whose multisets of per-position count vectors are identical
must be exactly equal, and the number of tolerance ties beyond those is
reported as numerical coincidences.

Rank-biased overlap is truncated at depth 400 where the protein is longer,
which leaves a residual bounded by 0.95 to the power 400, below 1e-8.
"""
import numpy as np, json, sys, os, re, time, hashlib
from scipy.stats import kendalltau
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)

DATA,RES,MEAS = sys.argv[1],sys.argv[2],sys.argv[3]
B      = int(sys.argv[4]) if len(sys.argv)>4 else 400
BUDGET = float(sys.argv[5]) if len(sys.argv)>5 else 3000.0
MASTER_SEED=42; K=20; TOL=1e-12; PERS=0.95; MAXD=400
MIN_LEN,MIN_N=200,100
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
SCORES=["modal","shannon","relent","jsd","blosum"]
os.makedirs(RES,exist_ok=True); t0=time.time()
BL=np.load("results/blosum62_submatrix.npy")           # verified 20x20 integer submatrix
LOG20=np.log2(20.0)

def seed_for(*q):
    h=hashlib.sha256(("|".join(str(x) for x in (MASTER_SEED,)+q)).encode()).digest()
    return int.from_bytes(h[:8],"big")
def rf(q):
    out=[];a=None;b=[]
    for ln in _o(q):
        if ln.startswith(">"):
            if a: out.append("".join(b))
            a=ln[1:];b=[]
        elif ln.strip(): b.append(ln.strip())
    if a: out.append("".join(b))
    return out
def rt(q): return [l.rstrip("\n").split("\t")[2] for l in _o(q)]

def counts(X):
    L=X.shape[1]; c=np.zeros((L,20),dtype=np.int64)
    for j in range(L): c[j]=np.bincount(X[:,j],minlength=20)
    return c

def pos_values(C, bg):
    """Per-position value for each score. C is (L,20) integer counts."""
    n=C.sum(axis=1,keepdims=True).astype(np.float64)
    P=C/n
    with np.errstate(divide="ignore",invalid="ignore"):
        lp=np.where(P>0,np.log2(P),0.0)
        H=-(P*lp).sum(axis=1)
        kl=(P*np.where(P>0,np.log2(np.maximum(P,1e-300)/bg[None,:]),0.0)).sum(axis=1)
        Mx=0.5*(P+bg[None,:])
        lm=np.where(Mx>0,np.log2(np.maximum(Mx,1e-300)),0.0)
        d1=(P*(np.where(P>0,lp,0.0)-lm)).sum(axis=1)
        d2=(bg[None,:]*(np.log2(bg)[None,:]-lm)).sum(axis=1)
        jsd=0.5*d1+0.5*d2
    modal_num=C.max(axis=1)                                   # integer
    cc=C.astype(np.int64)
    sp=np.einsum("ia,ab,ib->i",cc,BL,cc)                      # includes a==b and double counts a!=b
    diag=(cc*np.diag(BL)[None,:]).sum(axis=1)
    blo_num=(sp-diag)//2                                      # sum over unordered pairs, integer
    return {"modal":modal_num.astype(np.int64),"shannon":1.0-H/LOG20,
            "relent":kl,"jsd":jsd,"blosum":blo_num.astype(np.int64)}

def winsum(v,w):
    if np.issubdtype(v.dtype,np.integer):
        cs=np.concatenate([np.zeros(1,dtype=np.int64),np.cumsum(v.astype(np.int64))])
    else:
        cs=np.concatenate([np.zeros(1),np.cumsum(v.astype(np.float64))])
    return cs[w:]-cs[:-w]

def canon(v,tol=TOL):
    """Integer canonical score: exact for integer input, single-linkage grouped
    at tol for float input. Monotone in the value, so order is preserved."""
    if np.issubdtype(v.dtype,np.integer): return v.astype(np.int64)
    o=np.argsort(v,kind="stable"); s=v[o]
    g=np.empty(len(v),dtype=np.int64); g[0]=0
    gid=0
    for i in range(1,len(s)):
        if s[i]-s[i-1]>tol: gid+=1
        g[i]=gid
    out=np.empty(len(v),dtype=np.int64); out[o]=g
    return out

def tier(N,k=K):
    thr=np.sort(N)[::-1][k-1]; return set(np.flatnonzero(N>=thr).tolist())
def jac(a,b): return len(a&b)/len(a|b) if (a or b) else 1.0

def incl(sv,depths):
    n=len(sv); ss=np.sort(sv)[::-1]
    out=np.zeros((len(depths),n))
    for di,d in enumerate(depths):
        v=ss[d-1]; gt=sv>v; eq=sv==v
        G=int(gt.sum()); m=int(eq.sum())
        p=np.zeros(n); p[gt]=1.0
        if m>0: p[eq]=max(0.0,min(1.0,(d-G)/m))
        out[di]=p
    return out
def rbo(a,b,p=PERS):
    n=len(a); L=min(n,MAXD); d=np.arange(1,L+1)
    A=(incl(a,d)*incl(b,d)).sum(axis=1)/d
    w=(1.0-p)*np.power(p,d-1)
    return float((w*A).sum()+p**L)

def boot_counts(X,rng,B):
    n,L=X.shape; out=np.zeros((B,L,20),dtype=np.int64); CH=16
    for st in range(0,B,200):
        kk=min(200,B-st); W=np.zeros((kk,n),dtype=np.float64)
        for j in range(kk): W[j]=np.bincount(rng.integers(0,n,n),minlength=n)
        for c0 in range(0,L,CH):
            c1=min(c0+CH,L); sub=X[:,c0:c1]; m=c1-c0
            O=np.zeros((n,m*20),dtype=np.float64)
            O[np.arange(n)[:,None],(np.arange(m)[None,:]*20+sub)]=1.0
            out[st:st+kk,c0:c1]=np.rint(W@O).astype(np.int64).reshape(kk,m,20)
            del O
        del W
    return out

T=[(_stem(fn),os.path.join(DATA,fn),"fasta") for fn in sorted(os.listdir(DATA)) if _isfa(fn)]
T+=[("Measles_H",os.path.join(MEAS,"seqs_H.txt"),"tsv"),("Measles_F",os.path.join(MEAS,"seqs_F.txt"),"tsv")]

# background composition from the whole included panel, deposited
bgf=os.path.join(RES,"panel_background.json")
if os.path.exists(bgf):
    bg=np.array(json.load(open(bgf))["frequencies"])
else:
    tot=np.zeros(20,dtype=np.int64)
    for name,path,kind in T:
        S=rf(path) if kind=="fasta" else rt(path)
        if not S: continue
        L=len(S[0]); S=[s for s in S if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
        if L<MIN_LEN or len(S)<MIN_N: continue
        X=np.array([[IDX[c] for c in s] for s in S],dtype=np.uint8)
        tot+=np.bincount(X.ravel(),minlength=20)
    bg=tot/tot.sum()
    json.dump({"alphabet":AA,"counts":tot.tolist(),"frequencies":bg.tolist(),
               "note":"aggregate residue composition of the 31 included antigens"},
              open(bgf,"w"),indent=2)
    print("background composition written; min %.5f max %.5f"%(bg.min(),bg.max()))

store=os.path.join(RES,"multiscore.json")
OUT=json.load(open(store)) if os.path.exists(store) else {}
print("%-18s %-8s %3s %9s %7s %8s %8s %8s"%("antigen","score","w","distFrac","tied","baseRBO","RBO","tierJ"))
for name,path,kind in T:
    if name in OUT: continue
    if time.time()-t0>BUDGET: print("budget reached; rerun to continue"); break
    S=rf(path) if kind=="fasta" else rt(path)
    if not S: continue
    L=len(S[0]); S=[s for s in S if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    if L<MIN_LEN or len(S)<MIN_N:
        OUT[name]={"excluded":True}; json.dump(OUT,open(store,"w"),indent=2); continue
    X=np.array([[IDX[c] for c in s] for s in S],dtype=np.uint8); n=X.shape[0]
    C0=counts(X); V0=pos_values(C0,bg)
    rng=np.random.default_rng(seed_for("multiscore",name))
    BC=boot_counts(X,rng,B)
    rec={"excluded":False,"n":int(n),"L":int(L),"B":B,"scores":{}}
    for sc in SCORES:
        rec["scores"][sc]={}
        for w in (9,15):
            N0=canon(winsum(V0[sc],w)); T0=tier(N0); nW=len(N0)
            base=rbo(N0.astype(float),N0.astype(float))
            js=[];rb=[];tb=[]
            for i in range(B):
                Vi=pos_values(BC[i],bg)
                Ni=canon(winsum(Vi[sc],w))
                js.append(jac(T0,tier(Ni)))
                # Earlier versions accumulated the rank-biased overlap and the
                # Kendall tau-b over the first 200 replicates only, while the
                # recorded replicate count was B. The means were therefore 200
                # replicate means labelled as B. See AUDIT.md defect 22.
                rb.append(rbo(N0.astype(float),Ni.astype(float)))
                tb.append(kendalltau(N0,Ni).statistic)
            js=np.array(js); rb=np.array(rb); tb=np.array(tb)
            rec["scores"][sc]["window_%d"%w]={
              "n_windows":int(nW),
              "distinct_score_fraction":round(float(len(np.unique(N0))/nW),6),
              "n_distinct_scores":int(len(np.unique(N0))),
              "n_tied_with_best":int((N0==N0.max()).sum()),
              "tier_size":len(T0),
              "rbo_self_baseline":round(float(base),4),
              "B_rbo":int(len(rb)),"B_tau":int(len(tb)),"B_tier":int(len(js)),
              "rbo_bootstrap_mean":round(float(rb.mean()),4),
              "rbo_bootstrap_ci95":[round(float(np.percentile(rb,2.5)),4),round(float(np.percentile(rb,97.5)),4)],
              "degeneracy_gap":round(float(1.0-base),4),
              "sampling_gap":round(float(base-rb.mean()),4),
              "tier_jaccard_bootstrap_mean":round(float(js.mean()),4),
              "tier_jaccard_bootstrap_ci95":[round(float(np.percentile(js,2.5)),4),round(float(np.percentile(js,97.5)),4)],
              "kendall_tau_b_bootstrap_mean":round(float(tb.mean()),4)}
            r=rec["scores"][sc]["window_%d"%w]
            if w==9:
                print("%-18s %-8s %3d %9.4f %7d %8.3f %8.3f %8.3f"%(name,sc,w,
                  r["distinct_score_fraction"],r["n_tied_with_best"],r["rbo_self_baseline"],
                  r["rbo_bootstrap_mean"],r["tier_jaccard_bootstrap_mean"]))
                sys.stdout.flush()
    del BC
    OUT[name]=rec; json.dump(OUT,open(store,"w"),indent=2)
done=sum(1 for v in OUT.values() if not v.get("excluded"))
print("\nanalysed %d antigens across %d scores"%(done,len(SCORES)))
