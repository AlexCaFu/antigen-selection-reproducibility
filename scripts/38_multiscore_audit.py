"""Executed tests for the multi-score code, by defect class."""
import numpy as np, json, sys, importlib.util, itertools
spec=importlib.util.spec_from_file_location("ms","scripts/35_multiscore.py")
sys.argv=["x","data/panel","results","results","1","0"]   # deposit path repair, AUDIT.md defect 19
MS=importlib.util.module_from_spec(spec); spec.loader.exec_module(MS)
BL=np.load("results/blosum62_submatrix.npy")
bg=np.array(json.load(open("results/panel_background.json"))["frequencies"])
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
fail=0
def check(label, ok, detail=""):
    global fail
    if not ok: fail+=1
    print(("  PASS  " if ok else "  FAIL  ")+label+(("  "+detail) if detail else ""))

print("CLASS: double counting. BLOSUM sum of pairs against brute force.")
rng=np.random.default_rng(1)
for trial in range(5):
    n=rng.integers(3,40); col=rng.integers(0,20,n)
    brute=sum(BL[col[i],col[j]] for i,j in itertools.combinations(range(n),2))
    C=np.bincount(col,minlength=20)[None,:].astype(np.int64)
    got=MS.pos_values(C,bg)["blosum"][0]
    check("n=%2d brute=%6d formula=%6d"%(n,brute,got), int(brute)==int(got))

print("\nCLASS: silent coercion. Integer scores must stay integer, floats must not be cast.")
C=np.array([[5,3,2]+[0]*17],dtype=np.int64)
V=MS.pos_values(C,bg)
check("modal dtype integer", np.issubdtype(V["modal"].dtype,np.integer), str(V["modal"].dtype))
check("blosum dtype integer", np.issubdtype(V["blosum"].dtype,np.integer), str(V["blosum"].dtype))
for s in ("shannon","relent","jsd"):
    check("%s dtype float64"%s, V[s].dtype==np.float64, str(V[s].dtype))

print("\nCLASS: score orientation. Every score must increase with conservation.")
inv=np.zeros((1,20),dtype=np.int64); inv[0,0]=100            # fully invariant
uni=np.full((1,20),5,dtype=np.int64)                          # uniform
Vi=MS.pos_values(inv,bg); Vu=MS.pos_values(uni,bg)
for s in MS.SCORES:
    check("%s invariant > uniform"%s, float(Vi[s][0])>float(Vu[s][0]),
          "%.4f vs %.4f"%(float(Vi[s][0]),float(Vu[s][0])))

print("\nCLASS: numerical precision. Canonicalisation must group exactly equal values")
print("       and must not merge values that differ by more than the tolerance.")
v=np.array([1.0,1.0+1e-15,1.0+1e-14,1.0+1e-9,2.0,2.0])
g=MS.canon(v)
check("values within 1e-12 share a group", g[0]==g[1]==g[2], str(g.tolist()))
check("values separated by 1e-9 do not", g[0]!=g[3], str(g.tolist()))
check("exactly equal values share a group", g[4]==g[5], str(g.tolist()))
check("canonicalisation is order preserving", bool(np.all(np.argsort(g,kind='stable')==np.argsort(v,kind='stable'))))
iv=np.array([3,1,2,3],dtype=np.int64)
check("integer input is returned unchanged", bool(np.array_equal(MS.canon(iv),iv)))

print("\nCLASS: off-by-one. Window counts must equal L minus w plus 1.")
for L in (200,550,617,1261):
    for w in (9,15):
        got=len(MS.winsum(np.zeros(L),w))
        check("L=%4d w=%2d windows=%4d"%(L,w,got), got==L-w+1)

REC=[]
print("\nCLASS: structural ties against tolerance ties, on real data.")
import os,re
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
MEAS="results"
coincid=0; tested=0
for name,path,kind in [("Measles_F",os.path.join(MEAS,"seqs_F.txt"),"tsv"),
                       ("VZV_gE","data/panel/VZV_gE.fasta.gz","fasta"),
                       ("Rubella_E1","data/panel/Rubella_E1.fasta.gz","fasta")]:
    S=MS.rf(path) if kind=="fasta" else MS.rt(path)
    L=len(S[0]); S=[s for s in S if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    X=np.array([[IDX[c] for c in s] for s in S],dtype=np.uint8)
    C=MS.counts(X); V=MS.pos_values(C,bg)
    for sc in ("shannon","relent","jsd"):
        w=9; vals=MS.winsum(V[sc],w); g=MS.canon(vals)
        # structural key: multiset of per-position count vectors in the window
        keys=[tuple(sorted(tuple(C[j]) for j in range(i,i+w))) for i in range(len(vals))]
        from collections import defaultdict
        bykey=defaultdict(list)
        for i,k in enumerate(keys): bykey[k].append(i)
        struct_pairs=sum(len(v)*(len(v)-1)//2 for v in bykey.values())
        bygrp=defaultdict(list)
        for i,k in enumerate(g): bygrp[k].append(i)
        tol_pairs=sum(len(v)*(len(v)-1)//2 for v in bygrp.values())
        # every structurally identical pair must be in the same tolerance group
        ok=all(len(set(g[i] for i in v))==1 for v in bykey.values())
        tested+=1
        if tol_pairs>struct_pairs: coincid+=1
        check("%s %s: structural ties all captured (struct %d, tol %d)"%(name,sc,struct_pairs,tol_pairs), ok)
        REC.append({"antigen":name,"score":sc,"structural_pairs":int(struct_pairs),"tolerance_pairs":int(tol_pairs),"all_captured":bool(ok)})
print("  note: tolerance groups exceeded structural groups in %d of %d score and antigen"%(coincid,tested))
print("  combinations, which is expected where distinct count multisets give equal sums.")

print("\nCLASS: seed dependence. Per-antigen seeding must not depend on run order.")
a=MS.seed_for("multiscore","Measles_F"); b=MS.seed_for("multiscore","Measles_F")
c=MS.seed_for("multiscore","Measles_H")
check("same key gives same seed", a==b)
check("different antigens give different seeds", a!=c)

print("\nCLASS: truncation bound. RBO truncated at depth %d."%MS.MAXD)
res=MS.PERS**MS.MAXD
check("residual below 1e-8", res<1e-8, "0.95^%d = %.2e"%(MS.MAXD,res))
x=np.arange(50,0,-1).astype(float)
check("identical rankings give RBO 1 to within the residual", abs(MS.rbo(x,x)-1.0)<1e-9, "%.12f"%MS.rbo(x,x))

print("\nCLASS: external table. BLOSUM62 provenance.")
check("matrix is symmetric", bool(np.array_equal(BL,BL.T)))
check("matrix is integer", BL.dtype==np.int64)
check("known entry W,W = 11", BL[IDX['W'],IDX['W']]==11)
check("known entry C,C = 9", BL[IDX['C'],IDX['C']]==9)
check("known entry D,E = 2", BL[IDX['D'],IDX['E']]==2)

print("\nCLASS: background composition. Must be a probability vector over the 20 residues.")
check("sums to 1", abs(bg.sum()-1.0)<1e-12, "%.15f"%bg.sum())
check("all strictly positive", bool((bg>0).all()), "min %.5f"%bg.min())
check("length 20", len(bg)==20)

import json as _j
_j.dump(REC,open("results/tolerance_tie_audit.json","w"),indent=2)
print("written results/tolerance_tie_audit.json (%d records)"%len(REC))

print("\n%s: %d failures"%("AUDIT CLEAN" if fail==0 else "AUDIT FOUND DEFECTS", fail))
sys.exit(1 if fail else 0)
