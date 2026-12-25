"""Tie-aware panel analysis in exact integer arithmetic.

Why this replaces the floating-point version. Every position of a given
sequence set shares the same denominator n, so the modal frequency at
position j is an integer count m_j over n, and the mean modal frequency
over a window of width w is (sum of m_j over the window) / (w * n). The
numerator is an integer. Comparing numerators therefore settles ties,
the distinct-score count and the score-equivalence tier exactly, with no
tolerance and no dependence on summation order.

The earlier version accumulated window scores as floating-point cumulative
sums and counted distinct scores after rounding to twelve decimals. An
independent base-R reimplementation agreed exactly on every other
deterministic quantity but disagreed on the distinct score fraction for 15
of 62 antigen-width combinations, by 0.002 to 0.003, because the two
libraries accumulate the same sum in a different order and the rounding
then separates or merges mathematically identical scores differently. The
earlier version also built bootstrap modal frequencies in float32 while
comparing them with a tolerance of 1e-12, which is five orders of magnitude
below float32 resolution, so the tolerance did not do what it appeared to.

Bootstrap weights are integer multiplicities, so bootstrap numerators are
integers too and the same exact treatment applies. The matrix product is
carried in float64, which represents every integer arising here exactly,
and is rounded back to integers.

Each antigen and each draw is seeded from a stable key, so a resumed run
reproduces a fresh run exactly.
"""
import numpy as np, json, sys, os, re, time, hashlib
from scipy.stats import kendalltau
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)

DATA,RES,MEAS = sys.argv[1],sys.argv[2],sys.argv[3]
BUDGET=float(sys.argv[4]) if len(sys.argv)>4 else 3000.0
MASTER_SEED=42
B,K,NSUB = 1000,20,30
TAU_B=200
MIN_LEN,MIN_N,MATCH_N = 200,100,1000
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
os.makedirs(RES,exist_ok=True); t0=time.time()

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

def modal_counts(X):
    """Integer modal residue count per position."""
    n,L=X.shape
    c=np.zeros((L,20),dtype=np.int64)
    for j in range(L): c[j]=np.bincount(X[:,j],minlength=20)
    return c.max(axis=1), c

def win_num(m,w):
    """Integer window numerators: sum of modal counts over each window."""
    cs=np.concatenate([np.zeros(1,dtype=np.int64),np.cumsum(m.astype(np.int64))])
    return cs[w:]-cs[:-w]

def win_num_2d(M,w):
    cs=np.concatenate([np.zeros((M.shape[0],1),dtype=np.int64),
                       np.cumsum(M.astype(np.int64),axis=1)],axis=1)
    return cs[:,w:]-cs[:,:-w]

def tier_exact(N,k=K):
    """Every window whose numerator is at least the k-th largest. Exact."""
    thr=np.sort(N)[::-1][k-1]
    return set(np.flatnonzero(N>=thr).tolist())
def jac(a,b): return len(a&b)/len(a|b) if (a or b) else 1.0

def boot_modal_counts(X,rng,B):
    """B bootstrap replicates of the integer modal count vector."""
    n,L=X.shape
    out=np.zeros((B,L),dtype=np.int64); CH=20
    for st in range(0,B,250):
        kk=min(250,B-st)
        W=np.zeros((kk,n),dtype=np.float64)
        for j in range(kk): W[j]=np.bincount(rng.integers(0,n,n),minlength=n)
        for c0 in range(0,L,CH):
            c1=min(c0+CH,L); sub=X[:,c0:c1]; m=c1-c0
            O=np.zeros((n,m*20),dtype=np.float64)
            O[np.arange(n)[:,None],(np.arange(m)[None,:]*20+sub)]=1.0
            P=(W@O)                      # exact in float64 for these magnitudes
            out[st:st+kk,c0:c1]=np.rint(P).astype(np.int64).reshape(kk,m,20).max(axis=2)
            del O,P
        del W
    return out

def analyse(X,label,widths=(9,15)):
    n,L=X.shape
    m,c=modal_counts(X)
    p=c/n
    with np.errstate(divide="ignore",invalid="ignore"):
        ent=-np.where(p>0,p*np.log2(p),0.0).sum(axis=1)
    rng=np.random.default_rng(seed_for(label,"boot"))
    MB=boot_modal_counts(X,rng,B)
    r={"n":int(n),"L":int(L),"n_unique":int(len(np.unique(X,axis=0))),
       "invariant_pct":round(100*float((m==n).mean()),2),
       "mean_entropy_bits":round(float(ent.mean()),4)}
    for w in widths:
        N=win_num(m,w); nW=len(N); T=tier_exact(N)
        NB=win_num_2d(MB,w)
        jacs=np.array([jac(T,tier_exact(NB[i])) for i in range(B)])
        taus=np.array([kendalltau(N,NB[i]).statistic for i in range(min(B,TAU_B))])
        r["window_%d"%w]={
          "n_windows":int(nW),
          "score_denominator":int(w*n),
          "distinct_score_fraction":round(float(len(np.unique(N))/nW),6),
          "n_distinct_scores":int(len(np.unique(N))),
          "n_tied_with_best":int((N==N.max()).sum()),
          "tier_size":len(T),
          "tier_jaccard_bootstrap_mean":round(float(jacs.mean()),4),
          "tier_jaccard_bootstrap_ci95":[round(float(np.percentile(jacs,2.5)),4),
                                         round(float(np.percentile(jacs,97.5)),4)],
          "kendall_tau_b_bootstrap_mean":round(float(taus.mean()),4),
          "kendall_tau_b_bootstrap_ci95":[round(float(np.percentile(taus,2.5)),4),
                                          round(float(np.percentile(taus,97.5)),4)]}
    return r

def matched_variance(X,name,widths=(9,15),S=NSUB,Bm=500):
    n=X.shape[0]
    if n<MATCH_N: return None
    out={"S":S,"B":Bm,"match_n":MATCH_N}
    for w in widths:
        Js=[];DF=[];TS=[]
        for d in range(S):
            srng=np.random.default_rng(seed_for(name,"subsample",w,d))
            Y=X[srng.choice(n,MATCH_N,replace=False)]
            m,_=modal_counts(Y); N=win_num(m,w); T=tier_exact(N)
            DF.append(len(np.unique(N))/len(N)); TS.append(len(T))
            brng=np.random.default_rng(seed_for(name,"subboot",w,d))
            NB=win_num_2d(boot_modal_counts(Y,brng,Bm),w)
            Js.append(float(np.mean([jac(T,tier_exact(NB[i])) for i in range(Bm)])))
        Js=np.array(Js)
        out["window_%d"%w]={
          "tier_jaccard_across_draws_mean":round(float(Js.mean()),4),
          "tier_jaccard_across_draws_sd":round(float(Js.std(ddof=1)),4),
          "tier_jaccard_across_draws_ci95":[round(float(np.percentile(Js,2.5)),4),
                                            round(float(np.percentile(Js,97.5)),4)],
          "tier_jaccard_across_draws_min":round(float(Js.min()),4),
          "tier_jaccard_across_draws_max":round(float(Js.max()),4),
          "distinct_score_fraction_mean":round(float(np.mean(DF)),6),
          "tier_size_mean":round(float(np.mean(TS)),2)}
    return out

TARGETS=[]
for fn in sorted(os.listdir(DATA)):
    if _isfa(fn): TARGETS.append((_stem(fn),os.path.join(DATA,fn),"fasta"))
TARGETS.append(("Measles_H",os.path.join(MEAS,"seqs_H.txt"),"tsv"))
TARGETS.append(("Measles_F",os.path.join(MEAS,"seqs_F.txt"),"tsv"))

store=os.path.join(RES,"panel_exact.json")
OUT=json.load(open(store)) if os.path.exists(store) else {}
for name,path,kind in TARGETS:
    if name in OUT: continue
    if time.time()-t0>BUDGET: print("budget reached; rerun to continue"); break
    SQ=seqs_from_fasta(path) if kind=="fasta" else seqs_from_tsv(path)
    if not SQ: continue
    L=len(SQ[0])
    SQ=[s for s in SQ if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    if L<MIN_LEN or len(SQ)<MIN_N:
        OUT[name]={"excluded":True,"reason":"modal length %d, n %d"%(L,len(SQ))}
        json.dump(OUT,open(store,"w"),indent=2)
        print("%-18s EXCLUDED (len=%d n=%d)"%(name,L,len(SQ))); sys.stdout.flush(); continue
    X=np.array([[IDX[c] for c in s] for s in SQ],dtype=np.uint8)
    rec={"excluded":False,"full":analyse(X,name)}
    mv=matched_variance(X,name)
    if mv is not None: rec["matched_n1000_variance"]=mv
    OUT[name]=rec; json.dump(OUT,open(store,"w"),indent=2)
    f=rec["full"]; w9=f["window_9"]
    extra=""
    if mv: extra="  matchedJ=%.3f sd=%.3f"%(mv["window_9"]["tier_jaccard_across_draws_mean"],
                                            mv["window_9"]["tier_jaccard_across_draws_sd"])
    print("%-18s n=%6d L=%4d inv=%5.2f%% distFrac=%.4f tied=%4d J=%.3f%s"%(
        name,f["n"],f["L"],f["invariant_pct"],w9["distinct_score_fraction"],
        w9["n_tied_with_best"],w9["tier_jaccard_bootstrap_mean"],extra)); sys.stdout.flush()
done=sum(1 for v in OUT.values() if not v.get("excluded"))
print("\nanalysed %d, excluded %d, total %d"%(done,len(OUT)-done,len(OUT)))
