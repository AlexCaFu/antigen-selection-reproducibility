"""Does a score that resolves ties agree with the others about what to select?

The five-score run shows that distribution-based scores carry far less
degeneracy than the modal-frequency score, so their rankings are far more
reproducible under resampling. Reproducibility is not the same as validity. A
score can be made to resolve trivially by adding a tiebreaker unrelated to
conservation. Relative entropy and Jensen-Shannon divergence are measured
against a background composition, so two positions that are both completely
invariant receive different values according to which residue is fixed there:
a position fixed for a rare residue scores above one fixed for a common
residue. That breaks ties, and the information it adds is compositional, not
conservational.

The test is agreement between scores on the same data, with no resampling. If
each score reproducibly selects its own set, then the reproducibility gained
by resolving ties is method-specific rather than a property of the protein.
Within-score reproducibility under resampling is read from the five-score run
and placed beside the between-score agreement computed here.
"""
import numpy as np, json, os, re, sys, itertools, importlib.util
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
spec=importlib.util.spec_from_file_location("ms","scripts/35_multiscore.py")
sys.argv=["x","data/panel","results","results","1","0"]   # deposit path repair, AUDIT.md defect 19
MS=importlib.util.module_from_spec(spec); spec.loader.exec_module(MS)
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
SCORES=MS.SCORES; MEAS="results"
bg=np.array(json.load(open("results/panel_background.json"))["frequencies"])
MULTI=json.load(open("results/multiscore.json"))
T=[(_stem(fn),os.path.join("data/panel",fn),"fasta") for fn in sorted(os.listdir("data/panel")) if _isfa(fn)]
T+=[("Measles_H",os.path.join(MEAS,"seqs_H.txt"),"tsv"),("Measles_F",os.path.join(MEAS,"seqs_F.txt"),"tsv")]
OUT={}
print("%-18s %3s %-9s %-9s %8s %8s"%("antigen","w","score A","score B","tierJ","RBO"))
for name,path,kind in T:
    if MULTI.get(name,{}).get("excluded",True): continue
    S=MS.rf(path) if kind=="fasta" else MS.rt(path)
    L=len(S[0]); S=[s for s in S if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    X=np.array([[IDX[c] for c in s] for s in S],dtype=np.uint8)
    V=MS.pos_values(MS.counts(X),bg)
    rec={}
    for w in (9,15):
        N={sc:MS.canon(MS.winsum(V[sc],w)) for sc in SCORES}
        Tr={sc:MS.tier(N[sc]) for sc in SCORES}
        pw={}
        for a,b in itertools.combinations(SCORES,2):
            j=MS.jac(Tr[a],Tr[b]); r=MS.rbo(N[a].astype(float),N[b].astype(float))
            pw["%s|%s"%(a,b)]={"tier_jaccard":round(float(j),4),"rbo":round(float(r),4)}
            if w==9 and a=="modal":
                print("%-18s %3d %-9s %-9s %8.3f %8.3f"%(name,w,a,b,j,r))
        rec["window_%d"%w]=pw
    OUT[name]=rec
    sys.stdout.flush()
json.dump(OUT,open("results/between_score_agreement.json","w"),indent=2)

print("\nSummary: within-score reproducibility against between-score agreement, width 9")
import statistics as st
rows=[]
for name,rec in OUT.items():
    for a,b in itertools.combinations(SCORES,2):
        p=rec["window_9"]["%s|%s"%(a,b)]
        wa=MULTI[name]["scores"][a]["window_9"]; wb=MULTI[name]["scores"][b]["window_9"]
        rows.append((name,a,b,p["rbo"],p["tier_jaccard"],wa["rbo_bootstrap_mean"],wb["rbo_bootstrap_mean"]))
bt=[r[3] for r in rows]
print("between-score RBO over %d antigen pairs: median %.3f, 10th pct %.3f, 90th pct %.3f"%(
      len(bt),st.median(bt),np.percentile(bt,10),np.percentile(bt,90)))
wi=[]
for name in OUT:
    for sc in SCORES: wi.append(MULTI[name]["scores"][sc]["window_9"]["rbo_bootstrap_mean"])
print("within-score RBO over %d antigen score combinations: median %.3f"%(len(wi),st.median(wi)))
print()
for sc in SCORES:
    v=[MULTI[n]["scores"][sc]["window_9"]["rbo_bootstrap_mean"] for n in OUT]
    d=[MULTI[n]["scores"][sc]["window_9"]["distinct_score_fraction"] for n in OUT]
    bb=[r[3] for r in rows if sc in (r[1],r[2])]
    print("  %-8s within-score RBO median %.3f | distinct fraction median %.3f | between-score RBO median %.3f"%(
          sc,st.median(v),st.median(d),st.median(bb)))
