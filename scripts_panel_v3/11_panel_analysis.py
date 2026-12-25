"""Tie-aware stability of conservation-based window ranking across a panel of
viral vaccine antigens. Identical design to the measles analysis (v2).
Bootstrap is computed in position chunks so that large n remains tractable."""
import numpy as np, json, sys, os, re, collections
from scipy.stats import kendalltau
DATA, RES = sys.argv[1], sys.argv[2]; os.makedirs(RES, exist_ok=True)
rng = np.random.default_rng(42)
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
B, NSUB, K, EPS = 1000, 100, 20, 1e-12
PANEL={"InfluenzaA_H3_HA":566,"RSV_F":574,"DENV2_E":495,"Mumps_HN":582,"Rubella_E1":481}

def read_fasta(path):
    seqs, acc, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if acc: seqs[acc]="".join(buf)
            acc=line[1:].split()[0]; buf=[]
        else: buf.append(line.strip())
    if acc: seqs[acc]="".join(buf)
    return seqs

def tier(s,k=K):
    thr=np.sort(s)[::-1][k-1]; return set(np.where(s>=thr-EPS)[0].tolist())
def jac(a,b): return len(a&b)/len(a|b) if (a or b) else 1.0
def winsc(mf,w):
    cs=np.cumsum(np.concatenate([np.zeros((mf.shape[0],1)),mf],axis=1),axis=1)
    return (cs[:,w:]-cs[:,:-w])/w
def counts_from(X, rows=None):
    Y = X if rows is None else X[rows]
    n,L = Y.shape
    c = np.zeros((L,20), dtype=np.int32)
    for j in range(L): c[j]=np.bincount(Y[:,j], minlength=20)
    return c, n

OUT={}
for name,L in PANEL.items():
    seqs=read_fasta(os.path.join(DATA,name+".fasta"))
    keep=[s for s in seqs.values() if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    dropped=len(seqs)-len(keep)
    X=np.array([[IDX[c] for c in s] for s in keep],dtype=np.uint8)
    n=X.shape[0]
    c_full,_=counts_from(X); mf_full=c_full.max(axis=1)/n
    p=c_full/n
    with np.errstate(divide="ignore",invalid="ignore"):
        ent=-np.where(p>0,p*np.log2(p),0.0).sum(axis=1)
    nuniq=len(np.unique(X,axis=0))
    po={"n_retrieved":len(seqs),"n_dropped":dropped,"n":int(n),"L":int(L),"n_unique":int(nuniq),
        "invariant_positions":int((mf_full>=1).sum()),
        "invariant_pct":round(100*float((mf_full>=1).mean()),2),
        "mean_entropy_bits":round(float(ent.mean()),4),
        "median_entropy_bits":round(float(np.median(ent)),4)}
    # bootstrap modal frequencies, chunked over positions
    mf_b=np.zeros((B,L),dtype=np.float32)
    CH=40
    for st in range(0,B,250):
        kk=min(250,B-st)
        W=np.zeros((kk,n),dtype=np.float32)
        for j in range(kk): W[j]=np.bincount(rng.integers(0,n,n),minlength=n)
        for c0 in range(0,L,CH):
            c1=min(c0+CH,L); sub=X[:,c0:c1]; m=c1-c0
            O=np.zeros((n,m*20),dtype=np.float32)
            O[np.arange(n)[:,None]*0+np.arange(n)[:,None], (np.arange(m)[None,:]*20+sub)]=1.0
            mf_b[st:st+kk,c0:c1]=(W@O).reshape(kk,m,20).max(axis=2)/n
            del O
        del W
    for w in (9,15):
        s_full=winsc(mf_full[None,:],w)[0]; nW=len(s_full); T=tier(s_full)
        s_b=winsc(mf_b,w)
        taus=np.array([kendalltau(s_full,s_b[i]).statistic for i in range(B)])
        jacs=np.array([jac(T,tier(s_b[i])) for i in range(B)])
        curve=[]
        for ss in [10,25,50,100,250,500,1000,2000,5000,10000,20000]:
            if ss>n: continue
            jj=[]
            for _ in range(NSUB):
                sel=rng.choice(n,ss,replace=False)
                c2,_=counts_from(X,sel)
                s2=winsc((c2.max(axis=1)/ss)[None,:],w)[0]
                jj.append(jac(T,tier(s2)))
            curve.append({"n":int(ss),"tier_jaccard_mean":round(float(np.mean(jj)),4)})
        cu,_=counts_from(np.unique(X,axis=0))
        s_u=winsc((cu.max(axis=1)/nuniq)[None,:],w)[0]
        po["window_%d"%w]={"n_windows":nW,
            "n_distinct_scores":int(len(np.unique(np.round(s_full,12)))),
            "n_tied_with_best":int((s_full>=s_full.max()-EPS).sum()),
            "tier_size_at_k20":len(T),
            "kendall_tau_b_bootstrap_mean":round(float(taus.mean()),4),
            "tier_jaccard_bootstrap_mean":round(float(jacs.mean()),4),
            "tier_jaccard_bootstrap_ci95":[round(float(np.percentile(jacs,2.5)),4),
                                           round(float(np.percentile(jacs,97.5)),4)],
            "sample_size_curve":curve,
            "unique_vs_all_tier_jaccard":round(float(jac(T,tier(s_u))),4)}
    OUT[name]=po
    print("%-18s n=%6d uniq=%5d inv=%5.2f%%  w9: distinct=%4d tied=%3d J=%.3f [%.3f,%.3f] uniqJ=%.3f"%(
        name,n,nuniq,po["invariant_pct"],po["window_9"]["n_distinct_scores"],
        po["window_9"]["n_tied_with_best"],po["window_9"]["tier_jaccard_bootstrap_mean"],
        *po["window_9"]["tier_jaccard_bootstrap_ci95"],po["window_9"]["unique_vs_all_tier_jaccard"]))
    sys.stdout.flush()
json.dump(OUT,open(os.path.join(RES,"panel_analysis.json"),"w"),indent=2)
print("\nwritten:", os.path.join(RES,"panel_analysis.json"))
