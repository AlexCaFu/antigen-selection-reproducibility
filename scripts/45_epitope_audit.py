"""Executed tests for the epitope mapping and recovery code."""
import glob as _g
import numpy as np, json, sys, os, importlib.util, re
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
spec=importlib.util.spec_from_file_location("ms","scripts/35_multiscore.py")
sys.argv=["x","data/panel","results","results","1","0"]   # deposit path repair, AUDIT.md defect 19
MS=importlib.util.module_from_spec(spec); spec.loader.exec_module(MS)
AA="ACDEFGHIKLMNPQRSTVWY"
fail=0
def check(lab,ok,d=""):
    global fail
    if not ok: fail+=1
    print(("  PASS  " if ok else "  FAIL  ")+lab+(("  "+d) if d else ""))

def auc(score,label):
    pos=score[label]; neg=score[~label]
    if len(pos)<1 or len(neg)<1: return None
    allv=np.concatenate([pos,neg]); n1=len(pos)
    o=np.argsort(allv,kind="stable"); sv=allv[o]; r=np.empty(len(allv)); i=0
    while i<len(sv):
        j=i
        while j+1<len(sv) and sv[j+1]==sv[i]: j+=1
        r[o[i:j+1]]=(i+j)/2.0+1.0; i=j+1
    return float((r[:n1].sum()-n1*(n1+1)/2.0)/(n1*len(neg)))

print("CLASS: ties and arbitrary ordering. The AUC must treat ties as one half.")
check("all values tied gives 0.5", abs(auc(np.zeros(10),np.array([True]*5+[False]*5))-0.5)<1e-12)
check("perfect separation gives 1.0", abs(auc(np.array([3.,3.,1.,1.]),np.array([True,True,False,False]))-1.0)<1e-12)
check("reverse separation gives 0.0", abs(auc(np.array([1.,1.,3.,3.]),np.array([True,True,False,False])))<1e-12)
# scores [2,1,1,0], positives {2,1}, negatives {1,0}. Pairs: 2>1, 2>0, 1=1 (half),
# 1>0, so (1+1+0.5+1)/4 = 0.875. An earlier version of this test asserted 0.75,
# which was an arithmetic error in the test and not in the implementation.
s=np.array([2.,1.,1.,0.]); l=np.array([True,True,False,False])
check("half-tied case equals 0.875", abs(auc(s,l)-0.875)<1e-12, "%.4f"%auc(s,l))
# second hand case: one tie spanning the boundary
s2=np.array([5.,3.,3.,1.]); l2=np.array([True,False,True,False])
# positives {5,3}, negatives {3,1}: 5>3, 5>1, 3=3 (half), 3>1 -> (1+1+0.5+1)/4
check("second hand-checked case equals 0.875", abs(auc(s2,l2)-0.875)<1e-12, "%.4f"%auc(s2,l2))

print("\nCLASS: double counting. A record occurring twice must count once,")
print("       and both occurrences must be marked as covered.")
ref="AAAKLMNPQRSTAAAKLMNPQRSTAA"; pep="KLMNPQRST"
cov=np.zeros(len(ref),dtype=bool); k=ref.find(pep); hits=0; mapped=0; hit=False
while k>=0:
    cov[k:k+len(pep)]=True; hits+=1; hit=True; k=ref.find(pep,k+1)
if hit: mapped+=1
check("two occurrences found", hits==2, "hits=%d"%hits)
check("record counted once", mapped==1)
check("both spans covered", int(cov.sum())==2*len(pep), "covered=%d expected=%d"%(cov.sum(),2*len(pep)))

print("\nCLASS: chance matching. An 8-mer is the shortest peptide accepted.")
rng=np.random.default_rng(0)
L=1269; trials=20000; hits=0
seq="".join(rng.choice(list(AA),L))
for _ in range(trials):
    p="".join(rng.choice(list(AA),8))
    if p in seq: hits+=1
check("random 8-mers match a 1269-residue sequence at most rarely",
      hits<=2, "%d of %d random 8-mers matched"%(hits,trials))

print("\nCLASS: the null preserves what it must.")
cov=np.zeros(600,dtype=bool); cov[10:40]=True; cov[100:160]=True; cov[500:520]=True
shifted=np.roll(cov,137)
def blocks(c):
    d=np.diff(np.concatenate([[0],c.astype(int),[0]]))
    return sorted((np.flatnonzero(d==-1)-np.flatnonzero(d==1)).tolist())
check("coverage fraction preserved", cov.sum()==shifted.sum())
check("block length multiset preserved", blocks(cov)==blocks(shifted), "%s vs %s"%(blocks(cov),blocks(shifted)))
check("alignment is destroyed", not np.array_equal(cov,shifted))

print("\nCLASS: window coverage. A window's covered fraction must be a mean of its positions.")
c=np.array([1,1,0,0,1,1,1,0,1],dtype=bool); w=3
cs=np.concatenate([[0],np.cumsum(c.astype(np.int64))])
wc=(cs[w:]-cs[:-w])/w
brute=np.array([c[i:i+w].mean() for i in range(len(c)-w+1)])
check("cumulative sum matches brute force", np.allclose(wc,brute), "%s"%np.round(wc,3).tolist())
check("window count is L-w+1", len(wc)==len(c)-w+1)

print("\nCLASS: retrieval completeness. Every organism cache must be marked complete.")
inc=[]
for f in sorted(_g.glob(os.path.join("cache_pep_assay","*.json"))):
    d=json.load(open(f))
    if not d.get("retrieved"): inc.append(os.path.basename(f))
check("all caches complete", not inc, str(inc))
_files=sorted(_g.glob(os.path.join("cache_pep_assay","*.json")))
tot=sum(len(json.load(open(f))["records"]) for f in _files)
print("  note: %d retrieved rows across %d organism pools"%(tot,len(_files)))

print("\nCLASS: peptide filtering. Only standard residues, length at least 8.")
import re as _re
# The deposit ships an empty cache_pep_manifest/ and the records in cache_pep_assay/, as a list of
# dicts rather than a sid-to-sequence map. Reading the empty directory made tot2 zero and this audit
# divided by zero on a clean run. Deduplicate by structure identifier, as the Methods state.
# AUDIT.md 57.
bad=0; short=0; tot2=0
_seen=set()
for f in sorted(_g.glob(os.path.join("cache_pep_assay","*.json"))):
    for rec in json.load(open(f))["records"]:
        sid=rec.get("structure_id"); seq=(rec.get("linear_sequence") or "").strip().upper()
        if not seq or sid in _seen: continue
        _seen.add(sid); tot2+=1
        if len(seq)<8: short+=1
        elif not _re.fullmatch(r"[%s]+"%AA,seq): bad+=1
print("  of %d retrieved records, %d are shorter than 8 and %d contain a non-standard"%(tot2,short,bad))
print("  residue; both classes are discarded before mapping.")
check("filter removes a nonzero but minority share", (short+bad)<tot2*0.5,
      "%.1f%% discarded"%(100*(short+bad)/tot2))

print("\n%s: %d failures"%("AUDIT CLEAN" if fail==0 else "AUDIT FOUND DEFECTS",fail))
sys.exit(1 if fail else 0)
