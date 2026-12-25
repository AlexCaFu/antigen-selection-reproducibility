"""Does more sequence data fix an unreproducible ranking?

The decomposition separates irreproducibility into a degeneracy term, set by
how finely the conservation score resolves distinct windows, and a sampling
term, set by how much the score profile moves under resampling. The two
should respond to sample size differently. Sampling error must fall as n
grows. Degeneracy is a property of the protein's conservation structure, so
if a protein is genuinely invariant across its observed diversity, no number
of additional sequences can create score resolution that the biology does not
provide. This script tests that prediction.

The degeneracy term needs no bootstrap: the expected RBO between two
independent tie-breaks of one score vector is closed form, so the curve is
computed densely and cheaply across many sizes and draws. The sampling term
requires a bootstrap and is computed for six antigens chosen to span the
observed range, two dominated by degeneracy, two mixed and two dominated by
sampling.
"""
import numpy as np, json, sys, os, re, time, hashlib, importlib.util
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
spec=importlib.util.spec_from_file_location("rbo","scripts/28_rbo_tieaware.py")
RBO=importlib.util.module_from_spec(spec); spec.loader.exec_module(RBO)
DATA,RES,MEAS="data/panel","results","results"   # deposit path repair, AUDIT.md defect 19
MASTER_SEED=42; MIN_LEN,MIN_N=200,100; W=9
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
SIZES=[50,100,200,500,1000,2000,5000,10000]
DRAWS=25
BOOT_SIZES=[100,500,2000]; BOOT_DRAWS=5; B=150
BOOT_AG=["VZV_gE","SARSCoV2_S","Measles_F","RSV_F","Measles_H","InfluenzaA_H3_HA"]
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
def modal_counts(X):
    L=X.shape[1]; c=np.zeros((L,20),dtype=np.int64)
    for j in range(L): c[j]=np.bincount(X[:,j],minlength=20)
    return c.max(axis=1)
def win_num(m,w):
    cs=np.concatenate([np.zeros(1,dtype=np.int64),np.cumsum(m.astype(np.int64))])
    return cs[w:]-cs[:-w]
def boot_modal_counts(X,rng,B):
    n,L=X.shape; out=np.zeros((B,L),dtype=np.int64); CH=20
    for st in range(0,B,250):
        kk=min(250,B-st); Wt=np.zeros((kk,n),dtype=np.float64)
        for j in range(kk): Wt[j]=np.bincount(rng.integers(0,n,n),minlength=n)
        for c0 in range(0,L,CH):
            c1=min(c0+CH,L); sub=X[:,c0:c1]; m=c1-c0
            O=np.zeros((n,m*20),dtype=np.float64)
            O[np.arange(n)[:,None],(np.arange(m)[None,:]*20+sub)]=1.0
            out[st:st+kk,c0:c1]=np.rint(Wt@O).astype(np.int64).reshape(kk,m,20).max(axis=2)
            del O
        del Wt
    return out
T=[(_stem(fn),os.path.join(DATA,fn),"fasta") for fn in sorted(os.listdir(DATA)) if _isfa(fn)]
T+=[("Measles_H",os.path.join(MEAS,"seqs_H.txt"),"tsv"),("Measles_F",os.path.join(MEAS,"seqs_F.txt"),"tsv")]
OUT={}; t0=time.time()
print("degeneracy curves (closed form, no bootstrap)")
print(f"{'antigen':18}{'n':>7}  baseline RBO at n = " + " ".join(f"{s:>6}" for s in SIZES))
for name,path,kind in T:
    S=rf(path) if kind=="fasta" else rt(path)
    if not S: continue
    L=len(S[0]); S=[s for s in S if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    if L<MIN_LEN or len(S)<MIN_N: continue
    X=np.array([[IDX[c] for c in s] for s in S],dtype=np.uint8); n=X.shape[0]
    rec={"n_total":int(n),"L":int(L),"sizes":[],"baseline":[],"baseline_sd":[],
         "distinct_fraction":[],"tied_with_best":[]}
    for sz in SIZES+[n]:
        if sz>n: continue
        if sz in rec["sizes"]: continue
        bs=[];df=[];tb=[]
        nd=1 if sz==n else DRAWS
        for d in range(nd):
            rng=np.random.default_rng(seed_for(name,"size",sz,d))
            Y=X if sz==n else X[rng.choice(n,sz,replace=False)]
            N=win_num(modal_counts(Y),W).astype(float)
            bs.append(RBO.rbo_expected(N,N,0.95))
            df.append(len(np.unique(N))/len(N)); tb.append(int((N==N.max()).sum()))
        rec["sizes"].append(int(sz)); rec["baseline"].append(round(float(np.mean(bs)),4))
        rec["baseline_sd"].append(round(float(np.std(bs,ddof=1)) if nd>1 else 0.0,4))
        rec["distinct_fraction"].append(round(float(np.mean(df)),4))
        rec["tied_with_best"].append(round(float(np.mean(tb)),1))
    OUT[name]=rec
    cells=" ".join(f"{v:6.3f}" for v in rec["baseline"])
    print(f"{name:18}{n:>7}  {cells}")
    sys.stdout.flush()
print("\nsampling curves (bootstrap) for six representative antigens")
for name in BOOT_AG:
    path,kind=next(((p,k) for nme,p,k in T if nme==name))
    S=rf(path) if kind=="fasta" else rt(path)
    L=len(S[0]); S=[s for s in S if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    X=np.array([[IDX[c] for c in s] for s in S],dtype=np.uint8); n=X.shape[0]
    sc={"sizes":[],"rbo":[],"sampling_gap":[]}
    for sz in BOOT_SIZES+[n]:
        if sz>n or sz in sc["sizes"]: continue
        vals=[];gaps=[]
        nd=1 if sz==n else BOOT_DRAWS
        for d in range(nd):
            rng=np.random.default_rng(seed_for(name,"bsize",sz,d))
            Y=X if sz==n else X[rng.choice(n,sz,replace=False)]
            N=win_num(modal_counts(Y),W).astype(float)
            base=RBO.rbo_expected(N,N,0.95)
            brng=np.random.default_rng(seed_for(name,"bboot",sz,d))
            MB=boot_modal_counts(Y,brng,B)
            r=[RBO.rbo_expected(N,win_num(MB[i],W).astype(float),0.95) for i in range(B)]
            vals.append(float(np.mean(r))); gaps.append(base-float(np.mean(r)))
        sc["sizes"].append(int(sz)); sc["rbo"].append(round(float(np.mean(vals)),4))
        sc["sampling_gap"].append(round(float(np.mean(gaps)),4))
        print(f"  {name:18} n={sz:>6}  RBO={sc['rbo'][-1]:.3f}  sampling gap={sc['sampling_gap'][-1]:.3f}")
        sys.stdout.flush()
    OUT[name]["sampling_curve"]=sc
json.dump(OUT,open(os.path.join(RES,"sample_size_curves.json"),"w"),indent=2)
print("\nelapsed %.0fs; stored %d"%(time.time()-t0,len(OUT)))
