"""Tie-breaking-only baseline for the top-weighted metric.

The expected RBO between two independent uniform tie-breaks of the SAME score
vector involves no resampling at all. It therefore isolates the contribution
of score degeneracy to the irreproducibility of an ordered shortlist, before
any sampling variability is considered. With no ties it equals exactly 1, as
the self tests of script 28 confirm; with every score tied it equals the
expected overlap of two random subsets.

Reporting this next to the bootstrap RBO separates the two sources: the gap
from 1 to the baseline is degeneracy, and the gap from the baseline to the
bootstrap value is sampling.
"""
import numpy as np, json, sys, os, re, importlib.util
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
spec=importlib.util.spec_from_file_location("rbo","scripts/28_rbo_tieaware.py")
rbo=importlib.util.module_from_spec(spec)
spec.loader.exec_module(rbo)
DATA,RES,MEAS="data/panel","results","results"   # deposit path repair, AUDIT.md defect 19
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
MIN_LEN,MIN_N=200,100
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
T=[(_stem(fn),os.path.join(DATA,fn),"fasta") for fn in sorted(os.listdir(DATA)) if _isfa(fn)]
T+=[("Measles_H",os.path.join(MEAS,"seqs_H.txt"),"tsv"),("Measles_F",os.path.join(MEAS,"seqs_F.txt"),"tsv")]
OUT={}
print(f"{'antigen':18}{'w':>3}{'baseline.95':>12}{'bootstrap.95':>13}{'distFrac':>10}{'tiedBest':>9}")
boot=json.load(open("results/rbo_tieaware.json"))
ex=json.load(open("results/panel_exact.json"))
for name,path,kind in T:
    S=rf(path) if kind=="fasta" else rt(path)
    if not S: continue
    L=len(S[0]); S=[s for s in S if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    if L<MIN_LEN or len(S)<MIN_N: continue
    X=np.array([[IDX[c] for c in s] for s in S],dtype=np.uint8)
    m=modal_counts(X); rec={"n":int(X.shape[0]),"L":int(L)}
    for w in (9,15):
        N=win_num(m,w).astype(float)
        b95=rbo.rbo_expected(N,N,0.95); b90=rbo.rbo_expected(N,N,0.90)
        bo=boot[name]["window_%d"%w]["rbo_p95_mean"]
        e=ex[name]["full"]["window_%d"%w]
        rec["window_%d"%w]={"rbo_self_p95":round(b95,4),"rbo_self_p90":round(b90,4),
            "rbo_bootstrap_p95":bo,
            "degeneracy_gap":round(1.0-b95,4),
            "sampling_gap":round(b95-bo,4),
            "distinct_score_fraction":e["distinct_score_fraction"],
            "n_tied_with_best":e["n_tied_with_best"]}
        print(f"{name:18}{w:>3}{b95:>12.4f}{bo:>13.4f}{e['distinct_score_fraction']:>10.4f}{e['n_tied_with_best']:>9d}")
    OUT[name]=rec
json.dump(OUT,open("results/rbo_self_baseline.json","w"),indent=2)
print("\nstored %d"%len(OUT))
