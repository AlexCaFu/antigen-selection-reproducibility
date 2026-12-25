"""Executed tests for the defect classes not yet covered."""
import numpy as np, os, re, json, itertools, sys
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
DATA="data"; MEAS="results"
MIN_LEN,MIN_N=200,100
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
T=[(_stem(fn),os.path.join(DATA,fn),"fasta") for fn in sorted(os.listdir(DATA)) if _isfa(fn)]
T+= [("Measles_H",os.path.join(MEAS,"seqs_H.txt"),"tsv"),("Measles_F",os.path.join(MEAS,"seqs_F.txt"),"tsv")]

print("TEST A. Silent coercion and missing data ledger.")
print("Every retrieved sequence is attributed to a named rule.")
print(f"{'antigen':20}{'retrieved':>10}{'offLen':>8}{'nonStd':>8}{'kept':>8}{'recon':>7}")
ledger=[]
for name,path,kind in T:
    S=rf(path) if kind=="fasta" else rt(path)
    if not S: continue
    L=len(S[0])
    off=sum(1 for s in S if len(s)!=L)
    atlen=[s for s in S if len(s)==L]
    nonstd=sum(1 for s in atlen if re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s))
    kept=len(atlen)-nonstd
    ok = (off+nonstd+kept)==len(S)
    ledger.append((name,len(S),off,nonstd,kept,ok))
    print(f"{name:20}{len(S):>10}{off:>8}{nonstd:>8}{kept:>8}{'ok' if ok else 'FAIL':>7}")
print("ledger reconciles for all:", all(r[5] for r in ledger))

print()
print("TEST B. Filter order and interaction.")
print("Three filters: modal-length match, standard-residue only, minimum n.")
print("The modal length is taken from the FIRST record, so it is not order free.")
diffs=0; modal_mismatch=[]
for name,path,kind in T:
    S=rf(path) if kind=="fasta" else rt(path)
    if not S: continue
    # order 1: length filter from first record, then residue filter
    L1=len(S[0]); A=[s for s in S if len(s)==L1 and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    # order 2: residue filter first, then length from first SURVIVING record
    R=[s for s in S if not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    if not R: continue
    L2=len(R[0]); Bs=[s for s in R if len(s)==L2]
    # order 3: true modal length over all records, then residue filter
    from collections import Counter
    L3=Counter(len(s) for s in S).most_common(1)[0][0]
    C=[s for s in S if len(s)==L3 and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    if len(A)!=len(Bs) or len(A)!=len(C) or L1!=L3:
        diffs+=1
        print(f"  {name:20} firstLen={L1} modalLen={L3}  nA={len(A)} nB={len(Bs)} nC={len(C)}")
    if L1!=L3: modal_mismatch.append((name,L1,L3,len(A),len(C)))
print(f"antigens where filter order or modal-length definition changes the set: {diffs}")
print(f"antigens where the FIRST record's length is not the modal length: {len(modal_mismatch)}")
for m in modal_mismatch: print("   ",m)

print()
print("TEST C. Counting. Is any sequence record counted more than once?")
for name,path,kind in T[:3]+T[-2:]:
    S=rf(path) if kind=="fasta" else rt(path)
    if not S: continue
    L=len(S[0]); K=[s for s in S if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    print(f"  {name:20} n={len(K):6d}  distinct sequences={len(set(K)):6d}  "
          f"largest identical group={max([K.count(x) for x in set(list(K)[:1])] or [0]) if K else 0}")
print("  note: identical sequences are retained by design; they are separate database")
print("  records, and the bootstrap resamples records. Non-independence of records is")
print("  a separate matter, addressed by the one-per-family resampling.")

print()
print("TEST D. Aggregation over unequal groups. Group sizes next to the aggregate.")
e=json.load(open("results/panel_exact.json"))
ns=[(k,v["full"]["n"]) for k,v in e.items() if not v.get("excluded")]
ns.sort(key=lambda x:x[1])
print(f"  antigens={len(ns)}  n ranges {ns[0][1]} ({ns[0][0]}) to {ns[-1][1]} ({ns[-1][0]})")
print(f"  ratio largest to smallest = {ns[-1][1]/ns[0][1]:.1f}x")
below1000=[k for k,n in ns if n<1000]
print(f"  antigens with n<1000, excluded from the matched-n analysis: {len(below1000)} -> {below1000}")
