"""Top-weighted agreement: expected Rank-Biased Overlap under tie-breaking.

Why add this. The score-equivalence tier Jaccard treats every member of the
tier alike, so a window that is second and a window that is twentieth count
the same. Antigen selection does not work that way: the top of the list is
what gets carried forward. A top-weighted companion metric is therefore
needed, and a reviewer will ask why an unweighted set overlap was the only
agreement measure reported.

Definition used here, stated in full because the tie handling is the point.
Rank-Biased Overlap for two rankings with persistence p is

    RBO = (1 - p) * sum_{d=1..inf} p^(d-1) * A_d

where A_d is the proportion of overlap between the two top-d sets. For two
complete rankings over the same L items the overlap at depth L is 1 and the
tail beyond L contributes exactly p^L, so

    RBO = (1 - p) * sum_{d=1..L} p^(d-1) * A_d + p^L

with no extrapolation needed. Scores here are heavily tied, so a top-d set is
not determined by the scores alone. Rather than impose a tie-breaking rule,
this implementation takes the expectation of A_d over independent uniform
random tie-breaking in each ranking. For scores s at depth d, let v be the
d-th largest score, G the count of scores strictly greater than v and m the
count equal to v. An item is in the top-d set with probability 1 if its score
exceeds v, with probability (d - G) / m if it equals v, and 0 otherwise.
Because the two rankings are broken independently,

    E[|S_d intersect T_d|] = sum_i P_S(i) * P_T(i)

which is exact and closed form. With no ties this reduces to ordinary RBO.
The quantity is therefore an expectation over tie-breaks, not a value
obtained from one arbitrary break, which is the property the project requires.

Persistence. The expected depth examined under RBO is 1 / (1 - p). The
primary value is p = 0.95, giving expected depth 20, which matches the tier
depth k = 20 used throughout. p = 0.90 is reported as a sensitivity.

Attribution. RBO is due to Webber, Moffat and Zobel. The treatment of ties in
rank agreement follows the statistical convention of Kendall; Corsi and
Urbano give a generalised tie-aware RBO formulation. The expectation-over-
tie-breaks construction above is defined here explicitly and is not claimed
to be identical to theirs.
"""
import numpy as np, json, sys, os, re, time, hashlib
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)

def incl_matrix(s, depths):
    """Inclusion probabilities for each requested depth. Shape (len(depths), n)."""
    n=len(s)
    order=np.argsort(-s, kind="stable")
    ss=s[order]
    out=np.zeros((len(depths),n))
    for di,d in enumerate(depths):
        v=ss[d-1]
        gt=s>v
        eq=s==v
        G=int(gt.sum()); m=int(eq.sum())
        p=np.zeros(n)
        p[gt]=1.0
        if m>0:
            p[eq]=max(0.0,min(1.0,(d-G)/m))
        out[di]=p
    return out

def rbo_expected(sa, sb, p=0.95, max_depth=None):
    """Expected RBO over independent uniform tie-breaks, exact closed form."""
    n=len(sa); assert len(sb)==n
    L=n if max_depth is None else min(max_depth,n)
    depths=np.arange(1,L+1)
    PA=incl_matrix(sa,depths); PB=incl_matrix(sb,depths)
    A=(PA*PB).sum(axis=1)/depths
    w=(1.0-p)*np.power(p,depths-1)
    return float((w*A).sum() + p**L)

# ---------------------------------------------------------------- self tests
def _selftest():
    rng=np.random.default_rng(7)
    # 1. identical rankings, no ties -> 1
    s=rng.permutation(50).astype(float)
    assert abs(rbo_expected(s,s,0.9)-1.0)<1e-12, "identity failed"
    # 2. all scores tied -> every top-d set is a uniform random d-subset;
    #    E[A_d] = d/n, so RBO = (1-p) sum p^(d-1) d/n + p^n
    n=30; s0=np.zeros(n)
    d=np.arange(1,n+1); w=(1-0.9)*0.9**(d-1)
    expect=float((w*(d/n)).sum()+0.9**n)
    got=rbo_expected(s0,s0,0.9)
    assert abs(got-expect)<1e-12, f"all-tied failed {got} vs {expect}"
    # 3. agreement with brute-force Monte Carlo over random tie-breaks
    a=np.array([5.,5.,5.,3.,3.,2.,1.,1.,1.,0.])
    b=np.array([5.,3.,3.,3.,3.,2.,2.,1.,0.,0.])
    p=0.8; L=len(a); dd=np.arange(1,L+1); w=(1-p)*p**(dd-1)
    R=200000; tot=np.zeros(L)
    for _ in range(R):
        oa=np.lexsort((rng.random(L),-a)); ob=np.lexsort((rng.random(L),-b))
        for i,dv in enumerate(dd):
            tot[i]+=len(set(oa[:dv].tolist())&set(ob[:dv].tolist()))/dv
    mc=float((w*(tot/R)).sum()+p**L)
    ex=rbo_expected(a,b,p)
    assert abs(mc-ex)<2e-3, f"monte carlo mismatch exact={ex:.6f} mc={mc:.6f}"
    # 4. reversed ranking scores lower than identical
    assert rbo_expected(s,s[::-1],0.9) < rbo_expected(s,s,0.9)
    print("self tests passed: identity, all-tied closed form, Monte Carlo"
          f" (exact={ex:.6f} mc={mc:.6f}, |diff|={abs(ex-mc):.2e}), ordering")

# ---------------------------------------------------------------- panel run
def _panel_run():
  DATA,RES,MEAS = sys.argv[1],sys.argv[2],sys.argv[3]
  B=int(sys.argv[4]) if len(sys.argv)>4 else 500
  BUDGET=float(sys.argv[5]) if len(sys.argv)>5 else 3000.0
  MASTER_SEED=42; MIN_LEN,MIN_N=200,100
  AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
  os.makedirs(RES,exist_ok=True); t0=time.time()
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
          kk=min(250,B-st); W=np.zeros((kk,n),dtype=np.float64)
          for j in range(kk): W[j]=np.bincount(rng.integers(0,n,n),minlength=n)
          for c0 in range(0,L,CH):
              c1=min(c0+CH,L); sub=X[:,c0:c1]; m=c1-c0
              O=np.zeros((n,m*20),dtype=np.float64)
              O[np.arange(n)[:,None],(np.arange(m)[None,:]*20+sub)]=1.0
              out[st:st+kk,c0:c1]=np.rint(W@O).astype(np.int64).reshape(kk,m,20).max(axis=2)
              del O
          del W
      return out

  T=[(_stem(fn),os.path.join(DATA,fn),"fasta") for fn in sorted(os.listdir(DATA)) if _isfa(fn)]
  T+=[("Measles_H",os.path.join(MEAS,"seqs_H.txt"),"tsv"),("Measles_F",os.path.join(MEAS,"seqs_F.txt"),"tsv")]
  store=os.path.join(RES,"rbo_tieaware.json")
  OUT=json.load(open(store)) if os.path.exists(store) else {}
  print(f"{'antigen':18}{'w':>3}{'RBO.95':>9}{'ci95':>18}{'RBO.90':>9}")
  for name,path,kind in T:
      if name in OUT: continue
      if time.time()-t0>BUDGET: print("budget reached; rerun"); break
      S=rf(path) if kind=="fasta" else rt(path)
      if not S: continue
      L=len(S[0]); S=[s for s in S if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
      if L<MIN_LEN or len(S)<MIN_N:
          OUT[name]={"excluded":True}; json.dump(OUT,open(store,"w"),indent=2); continue
      X=np.array([[IDX[c] for c in s] for s in S],dtype=np.uint8)
      rec={"excluded":False,"n":int(X.shape[0]),"L":int(L),"B":B,"persistence":[0.95,0.90]}
      for w in (9,15):
          m=modal_counts(X); N0=win_num(m,w).astype(float)
          rng=np.random.default_rng(seed_for(name,"rbo",w))
          MB=boot_modal_counts(X,rng,B)
          r95=[];r90=[]
          for i in range(B):
              Nb=win_num(MB[i],w).astype(float)
              r95.append(rbo_expected(N0,Nb,0.95)); r90.append(rbo_expected(N0,Nb,0.90))
          r95=np.array(r95); r90=np.array(r90)
          rec["window_%d"%w]={
            "rbo_p95_mean":round(float(r95.mean()),4),
            "rbo_p95_ci95":[round(float(np.percentile(r95,2.5)),4),round(float(np.percentile(r95,97.5)),4)],
            "rbo_p90_mean":round(float(r90.mean()),4),
            "rbo_p90_ci95":[round(float(np.percentile(r90,2.5)),4),round(float(np.percentile(r90,97.5)),4)]}
          print(f"{name:18}{w:>3}{rec['window_%d'%w]['rbo_p95_mean']:>9.4f}"
                f"  [{rec['window_%d'%w]['rbo_p95_ci95'][0]:.3f},{rec['window_%d'%w]['rbo_p95_ci95'][1]:.3f}]"
                f"{rec['window_%d'%w]['rbo_p90_mean']:>9.4f}"); sys.stdout.flush()
      OUT[name]=rec; json.dump(OUT,open(store,"w"),indent=2)
  print("\nstored %d"%len(OUT))

if __name__=="__main__":
    if len(sys.argv)==1: _selftest()
    else: _panel_run()
