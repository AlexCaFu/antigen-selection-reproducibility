"""Is the R and Python disagreement in the bootstrap mean Monte Carlo error?

Three independent R runs placed Measles F at width 15 consistently below the
Python value, which a single run's Monte Carlo standard error does not
comfortably explain. A single run of either implementation cannot settle this.
This script runs the Python estimator many times with independent seeds, so
the Python sampling distribution of the estimate is measured rather than
assumed. The R side is run separately with the same number of seeds, and the
two means are compared against the standard error of the difference.
"""
import numpy as np, json, sys, hashlib
sys.path.insert(0,"scripts")
import importlib.util
spec=importlib.util.spec_from_file_location("ex","scripts/25_exact_panel_analysis.py")
# import the module's functions without running its panel driver
src=open("scripts/25_exact_panel_analysis.py").read()
head=src.split("def analyse(")[0]
ns={"__name__":"ex"}
import sys as _s; _s.argv=["25_exact_panel_analysis.py","data/panel","results","out.json","3000"]
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
exec(compile(head,"ex","exec"),ns)
modal_counts=ns["modal_counts"]; win_num=ns["win_num"]; win_num_2d=ns["win_num_2d"]
tier_exact=ns["tier_exact"]; jac=ns["jac"]; boot_modal_counts=ns["boot_modal_counts"]

def read_tsv(path):
    return [l.split("\t")[-1].strip() for l in open(path) if l.strip()]
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
def encode(seqs):
    L=max(set(len(s) for s in seqs), key=[len(s) for s in seqs].count)
    keep=[s for s in seqs if len(s)==L and all(ch in IDX for ch in s)]
    return np.array([[IDX[ch] for ch in s] for s in keep],dtype=np.int8)

CASES=[("Measles_F","results/seqs_F.txt",15),
       ("Measles_F","results/seqs_F.txt",9),
       ("Measles_H","results/seqs_H.txt",9),
       ("Measles_H","results/seqs_H.txt",15)]
PY_REF={("Measles_F",15):0.4726,("Measles_F",9):0.5312,
        ("Measles_H",9):0.6785,("Measles_H",15):0.9000}
B=4000; REPS=8
out={}
print("%-11s %3s %8s %8s %8s  %8s %8s"%("antigen","w","py_mean","py_sd","py_sem","deposited","z_dep"))
for name,path,w in CASES:
    X=encode(read_tsv(path)); m,_=modal_counts(X)
    N=win_num(m,w); T=tier_exact(N)
    vals=[]
    for rep in range(REPS):
        s=int.from_bytes(hashlib.sha256(("crosslang|%s|%d|%d"%(name,w,rep)).encode()).digest()[:8],"big")
        MB=boot_modal_counts(X,np.random.default_rng(s),B)
        NB=win_num_2d(MB,w)
        vals.append(float(np.mean([jac(T,tier_exact(NB[i])) for i in range(B)])))
    v=np.array(vals); sem=v.std(ddof=1)/np.sqrt(REPS)
    dep=PY_REF[(name,w)]; z=(dep-v.mean())/sem
    print("%-11s %3d %8.4f %8.4f %8.4f  %8.4f %8.2f"%(name,w,v.mean(),v.std(ddof=1),sem,dep,z))
    out["%s_w%d"%(name,w)]={"python_rep_mean":round(float(v.mean()),5),
        "python_rep_sd":round(float(v.std(ddof=1)),5),"python_rep_sem":round(float(sem),5),
        "python_reps":[round(x,5) for x in vals],"deposited_single_run":dep,"B":B,"reps":REPS}
json.dump(out,open("results/crosslang_bootstrap_python.json","w"),indent=2)
print("\nwritten results/crosslang_bootstrap_python.json")
