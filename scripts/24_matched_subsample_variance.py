"""Subsample-selection variance of the matched-n analysis.

The matched-n analysis in v1 and v2 of script 21 draws ONE subsample of
MATCH_N sequences per antigen. Reseeding showed that the tier Jaccard for
some antigens moves by up to 0.28 when only that draw changes, so a single
draw is not an estimate. This script repeats the draw S times per antigen
and reports the mean and the 2.5/97.5 percentiles across draws, alongside
the bootstrap-within-draw mean, so the two variance sources are separated.
Each draw's generator is seeded from a stable key, so the run is resumable
and reproduces exactly.
"""
import numpy as np, json, sys, os, re, time, hashlib
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
DATA,RES,MEAS = sys.argv[1],sys.argv[2],sys.argv[3]
S     = int(sys.argv[4]) if len(sys.argv)>4 else 30
B     = int(sys.argv[5]) if len(sys.argv)>5 else 500
BUDGET= float(sys.argv[6]) if len(sys.argv)>6 else 3000.0
MASTER_SEED=42
os.makedirs(RES,exist_ok=True); t0=time.time()
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
K,EPS = 20,1e-12
MIN_LEN,MIN_N,MATCH_N = 200,100,1000

def seed_for(*parts):
    h=hashlib.sha256(("|".join(str(x) for x in (MASTER_SEED,)+parts)).encode()).digest()
    return int.from_bytes(h[:8],"big")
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
def modal_freq(Y):
    n,L=Y.shape; c=np.zeros((L,20),dtype=np.int32)
    for j in range(L): c[j]=np.bincount(Y[:,j],minlength=20)
    return c.max(axis=1)/n
def boot_mf(X,rng,B):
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

TARGETS=[]
for fn in sorted(os.listdir(DATA)):
    if _isfa(fn): TARGETS.append((_stem(fn),os.path.join(DATA,fn),"fasta"))
TARGETS.append(("Measles_H",os.path.join(MEAS,"seqs_H.txt"),"tsv"))
TARGETS.append(("Measles_F",os.path.join(MEAS,"seqs_F.txt"),"tsv"))

store=os.path.join(RES,"matched_subsample_variance.json")
OUT=json.load(open(store)) if os.path.exists(store) else {}
for name,path,kind in TARGETS:
    if name in OUT: continue
    if time.time()-t0>BUDGET: print("budget reached; rerun to continue"); break
    SQ=seqs_from_fasta(path) if kind=="fasta" else seqs_from_tsv(path)
    if not SQ: continue
    L=len(SQ[0])
    SQ=[s for s in SQ if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    if L<MIN_LEN or len(SQ)<MATCH_N:
        OUT[name]={"eligible":False,"reason":"L=%d n=%d"%(L,len(SQ))}
        json.dump(OUT,open(store,"w"),indent=2); continue
    X=np.array([[IDX[c] for c in s] for s in SQ],dtype=np.uint8)
    rec={"eligible":True,"n_total":int(X.shape[0]),"L":int(L),"S":S,"B":B}
    for w in (9,15):
        Js=[];DF=[];TS=[]
        for d in range(S):
            srng=np.random.default_rng(seed_for(name,"subsample",w,d))
            sel=srng.choice(X.shape[0],MATCH_N,replace=False)
            Y=X[sel]
            mf=modal_freq(Y); s=winsc(mf[None,:],w)[0]
            T=tier(s); DF.append(len(np.unique(np.round(s,12)))/len(s)); TS.append(len(T))
            brng=np.random.default_rng(seed_for(name,"boot",w,d))
            sb=winsc(boot_mf(Y,brng,B),w)
            Js.append(float(np.mean([jac(T,tier(sb[i])) for i in range(B)])))
        Js=np.array(Js)
        rec["window_%d"%w]={
          "tier_jaccard_across_draws_mean":round(float(Js.mean()),4),
          "tier_jaccard_across_draws_sd":round(float(Js.std(ddof=1)),4),
          "tier_jaccard_across_draws_ci95":[round(float(np.percentile(Js,2.5)),4),
                                            round(float(np.percentile(Js,97.5)),4)],
          "tier_jaccard_across_draws_min":round(float(Js.min()),4),
          "tier_jaccard_across_draws_max":round(float(Js.max()),4),
          "distinct_score_fraction_mean":round(float(np.mean(DF)),4),
          "tier_size_mean":round(float(np.mean(TS)),2)}
    OUT[name]=rec; json.dump(OUT,open(store,"w"),indent=2)
    r9=rec["window_9"]
    print("%-18s n=%6d  J9=%.3f sd=%.3f [%.3f,%.3f] range=%.3f"%(
        name,rec["n_total"],r9["tier_jaccard_across_draws_mean"],r9["tier_jaccard_across_draws_sd"],
        r9["tier_jaccard_across_draws_ci95"][0],r9["tier_jaccard_across_draws_ci95"][1],
        r9["tier_jaccard_across_draws_max"]-r9["tier_jaccard_across_draws_min"]))
    sys.stdout.flush()
print("\nstored %d"%len(OUT))
