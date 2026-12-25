"""Sensitivity of the primary metric to record-level redundancy.

The bootstrap resamples database records. Many records are byte-identical,
so a record-level bootstrap treats repeated copies of one sequence as
repeated independent observations and reports an interval narrower than the
information in the data supports. This script recomputes the tier Jaccard
under three resampling units and reports all three, so the dependence of the
headline interval on that choice is visible.

  records   resample the n records with replacement (the original procedure)
  distinct  resample the u distinct sequences with replacement, unweighted
  capped    resample records, but cap any one distinct sequence's multiplicity
            at the median multiplicity, so no single haplotype dominates
"""
import numpy as np, json, sys, os, re, time, hashlib
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
DATA,RES,MEAS = sys.argv[1],sys.argv[2],sys.argv[3]
B=int(sys.argv[4]) if len(sys.argv)>4 else 500
BUDGET=float(sys.argv[5]) if len(sys.argv)>5 else 3000.0
MASTER_SEED=42; K=20; MIN_LEN,MIN_N=200,100
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
os.makedirs(RES,exist_ok=True); t0=time.time()
def seed_for(*p):
    h=hashlib.sha256(("|".join(str(x) for x in (MASTER_SEED,)+p)).encode()).digest()
    return int.from_bytes(h[:8],"big")
def rf(p):
    out=[];a=None;b=[]
    for ln in _o(p):
        if ln.startswith(">"):
            if a: out.append("".join(b))
            a=ln[1:];b=[]
        elif ln.strip(): b.append(ln.strip())
    if a: out.append("".join(b))
    return out
def rt(p): return [l.rstrip("\n").split("\t")[2] for l in _o(p)]
def modal_counts(X):
    L=X.shape[1]; c=np.zeros((L,20),dtype=np.int64)
    for j in range(L): c[j]=np.bincount(X[:,j],minlength=20)
    return c.max(axis=1)
def modal_counts_w(U,wt):
    """Modal counts for a weighted multiset of distinct rows."""
    L=U.shape[1]; out=np.zeros(L,dtype=np.int64)
    for j in range(L):
        out[j]=np.bincount(U[:,j],weights=wt,minlength=20).max()
    return out
def win_num(m,w):
    cs=np.concatenate([np.zeros(1,dtype=np.int64),np.cumsum(m.astype(np.int64))])
    return cs[w:]-cs[:-w]
def tier(N,k=K):
    thr=np.sort(N)[::-1][k-1]; return set(np.flatnonzero(N>=thr).tolist())
def jac(a,b): return len(a&b)/len(a|b) if (a or b) else 1.0

T=[(_stem(fn),os.path.join(DATA,fn),"fasta") for fn in sorted(os.listdir(DATA)) if _isfa(fn)]
T+=[("Measles_H",os.path.join(MEAS,"seqs_H.txt"),"tsv"),("Measles_F",os.path.join(MEAS,"seqs_F.txt"),"tsv")]
store=os.path.join(RES,"redundancy_sensitivity.json")
OUT=json.load(open(store)) if os.path.exists(store) else {}
print(f"{'antigen':18}{'n':>7}{'uniq':>6}{'maxdup':>7}  {'J_records':>9}{'J_distinct':>11}{'J_capped':>9}")
for name,path,kind in T:
    if name in OUT: continue
    if time.time()-t0>BUDGET: print("budget reached"); break
    S=rf(path) if kind=="fasta" else rt(path)
    if not S: continue
    L=len(S[0]); S=[s for s in S if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    if L<MIN_LEN or len(S)<MIN_N:
        OUT[name]={"excluded":True}; json.dump(OUT,open(store,"w"),indent=2); continue
    X=np.array([[IDX[c] for c in s] for s in S],dtype=np.uint8)
    U,inv,cnts=np.unique(X,axis=0,return_inverse=True,return_counts=True)
    n=X.shape[0]; u=U.shape[0]
    rec={"excluded":False,"n":int(n),"n_distinct":int(u),
         "max_multiplicity":int(cnts.max()),"median_multiplicity":float(np.median(cnts))}
    cap=max(1,int(np.median(cnts)))
    capped_w=np.minimum(cnts,cap).astype(float)
    for w in (9,15):
        m0=modal_counts(X); N0=win_num(m0,w); T0=tier(N0)
        res={}
        # records
        rng=np.random.default_rng(seed_for(name,"rec",w)); js=[]
        for b in range(B):
            wt=np.bincount(rng.integers(0,n,n),minlength=n).astype(float)
            wu=np.bincount(inv,weights=wt,minlength=u)
            js.append(jac(T0,tier(win_num(modal_counts_w(U,wu),w))))
        res["records"]=js
        # distinct
        rng=np.random.default_rng(seed_for(name,"dist",w))
        mD=modal_counts_w(U,np.ones(u)); TD=tier(win_num(mD,w)); js=[]
        for b in range(B):
            wu=np.bincount(rng.integers(0,u,u),minlength=u).astype(float)
            js.append(jac(TD,tier(win_num(modal_counts_w(U,wu),w))))
        res["distinct"]=js
        # capped
        rng=np.random.default_rng(seed_for(name,"cap",w))
        mC=modal_counts_w(U,capped_w); TC=tier(win_num(mC,w)); js=[]
        tot=int(capped_w.sum())
        pr=capped_w/capped_w.sum()
        for b in range(B):
            wu=rng.multinomial(tot,pr).astype(float)
            js.append(jac(TC,tier(win_num(modal_counts_w(U,wu),w))))
        res["capped"]=js
        rec["window_%d"%w]={k:{"mean":round(float(np.mean(v)),4),
            "ci95":[round(float(np.percentile(v,2.5)),4),round(float(np.percentile(v,97.5)),4)],
            "width":round(float(np.percentile(v,97.5)-np.percentile(v,2.5)),4)}
            for k,v in res.items()}
    OUT[name]=rec; json.dump(OUT,open(store,"w"),indent=2)
    r=rec["window_9"]
    print(f"{name:18}{n:>7}{u:>6}{int(cnts.max()):>7}  {r['records']['mean']:>9.4f}"
          f"{r['distinct']['mean']:>11.4f}{r['capped']['mean']:>9.4f}"); sys.stdout.flush()
print("\nstored %d"%len(OUT))
