"""Tie-aware stability across the full antigen panel, at full depth and at a
matched sample size. Resumable: completed antigens are skipped.

v2: each antigen draws from a generator seeded from a stable key derived from
the antigen name and the analysis label, so a resumed run reproduces a fresh
run exactly. v1 consumed one global generator in loop order, which made the
bootstrap draws depend on how many antigens a given invocation happened to
skip."""
import numpy as np, json, sys, os, re, time, hashlib
from scipy.stats import kendalltau
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
DATA,RES,MEAS = sys.argv[1],sys.argv[2],sys.argv[3]
BUDGET=float(sys.argv[4]) if len(sys.argv)>4 else 480.0
os.makedirs(RES,exist_ok=True); t0=time.time()
MASTER_SEED=42
def seed_for(*parts):
    h=hashlib.sha256(("|".join(str(x) for x in (MASTER_SEED,)+parts)).encode()).digest()
    return int.from_bytes(h[:8],"big")
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
B,K,EPS,NSUB = 1000,20,1e-12,50
MIN_LEN,MIN_N,MATCH_N = 200,100,1000
store=os.path.join(RES,"full_panel.json")
OUT=json.load(open(store)) if os.path.exists(store) else {}

def seqs_from_fasta(p):
    out=[];a=None;b=[]
    for ln in _o(p):
        if ln.startswith(">"):
            if a: out.append("".join(b))
            a=ln[1:]; b=[]
        elif ln.strip(): b.append(ln.strip())
    if a: out.append("".join(b))
    return out
def seqs_from_tsv(p): return [l.rstrip("\n").split("\t")[2] for l in _o(p)]
def tier(s,k=K):
    thr=np.sort(s)[::-1][k-1]; return set(np.where(s>=thr-EPS)[0].tolist())
def jac(a,b): return len(a&b)/len(a|b) if (a or b) else 1.0
def winsc(mf,w):
    cs=np.cumsum(np.concatenate([np.zeros((mf.shape[0],1)),mf],axis=1),axis=1)
    return (cs[:,w:]-cs[:,:-w])/w
def counts(X,rows=None):
    Y=X if rows is None else X[rows]; n,L=Y.shape
    c=np.zeros((L,20),dtype=np.int32)
    for j in range(L): c[j]=np.bincount(Y[:,j],minlength=20)
    return c,n
def boot_mf(X,rng):
    n,L=X.shape; mf=np.zeros((B,L),dtype=np.float32); CH=40
    for st in range(0,B,250):
        kk=min(250,B-st); W=np.zeros((kk,n),dtype=np.float32)
        for j in range(kk): W[j]=np.bincount(rng.integers(0,n,n),minlength=n)
        for c0 in range(0,L,CH):
            c1=min(c0+CH,L); sub=X[:,c0:c1]; m=c1-c0
            O=np.zeros((n,m*20),dtype=np.float32)
            O[np.arange(n)[:,None],(np.arange(m)[None,:]*20+sub)]=1.0
            mf[st:st+kk,c0:c1]=(W@O).reshape(kk,m,20).max(axis=2)/n
            del O
        del W
    return mf
def analyse(X,label):
    rng=np.random.default_rng(seed_for(label,"boot"))
    n,L=X.shape; c,_=counts(X); mf=c.max(axis=1)/n
    p=c/n
    with np.errstate(divide="ignore",invalid="ignore"):
        ent=-np.where(p>0,p*np.log2(p),0.0).sum(axis=1)
    mfb=boot_mf(X,rng)
    r={"n":int(n),"L":int(L),"n_unique":int(len(np.unique(X,axis=0))),
       "invariant_pct":round(100*float((mf>=1).mean()),2),
       "mean_entropy_bits":round(float(ent.mean()),4)}
    for w in (9,15):
        s=winsc(mf[None,:],w)[0]; nW=len(s); T=tier(s)
        sb=winsc(mfb,w)
        jacs=np.array([jac(T,tier(sb[i])) for i in range(B)])
        taus=np.array([kendalltau(s,sb[i]).statistic for i in range(min(B,200))])
        r["window_%d"%w]={"n_windows":nW,
          "distinct_score_fraction":round(float(len(np.unique(np.round(s,12)))/nW),4),
          "n_tied_with_best":int((s>=s.max()-EPS).sum()),
          "tier_size":len(T),
          "tier_jaccard_bootstrap_mean":round(float(jacs.mean()),4),
          "tier_jaccard_bootstrap_ci95":[round(float(np.percentile(jacs,2.5)),4),
                                         round(float(np.percentile(jacs,97.5)),4)],
          "kendall_tau_b_bootstrap_mean":round(float(taus.mean()),4)}
    return r

TARGETS=[]
for fn in sorted(os.listdir(DATA)):
    if _isfa(fn): TARGETS.append((_stem(fn),os.path.join(DATA,fn),"fasta"))
TARGETS.append(("Measles_H",os.path.join(MEAS,"seqs_H.txt"),"tsv"))
TARGETS.append(("Measles_F",os.path.join(MEAS,"seqs_F.txt"),"tsv"))

for name,path,kind in TARGETS:
    if name in OUT: continue
    if time.time()-t0>BUDGET:
        print("time budget reached; rerun to continue"); break
    S=seqs_from_fasta(path) if kind=="fasta" else seqs_from_tsv(path)
    if not S: continue
    L=len(S[0])
    S=[s for s in S if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    if L<MIN_LEN or len(S)<MIN_N:
        OUT[name]={"excluded":True,"reason":"modal length %d, n %d"%(L,len(S))}
        json.dump(OUT,open(store,"w"),indent=2)
        print("%-18s EXCLUDED (len=%d n=%d)"%(name,L,len(S))); sys.stdout.flush(); continue
    X=np.array([[IDX[c] for c in s] for s in S],dtype=np.uint8)
    rec={"excluded":False,"full":analyse(X,name)}
    if X.shape[0]>=MATCH_N:
        srng=np.random.default_rng(seed_for(name,"match"))
        sel=srng.choice(X.shape[0],MATCH_N,replace=False)
        rec["matched_n1000"]=analyse(X[sel],name+"@1000")
    OUT[name]=rec; json.dump(OUT,open(store,"w"),indent=2)
    f=rec["full"]; w=f["window_9"]
    print("%-18s n=%6d L=%4d inv=%5.2f%% distFrac=%.3f tied=%4d J=%.3f%s"%(
        name,f["n"],f["L"],f["invariant_pct"],w["distinct_score_fraction"],
        w["n_tied_with_best"],w["tier_jaccard_bootstrap_mean"],
        "  [matched]" if "matched_n1000" in rec else "")); sys.stdout.flush()
done=sum(1 for v in OUT.values() if not v.get("excluded"))
print("\nanalysed %d, excluded %d, total stored %d"%(done,len(OUT)-done,len(OUT)))
