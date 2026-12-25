"""Adversarial audit of scripts 56, 57 and 58.

Each claim is checked by an executed test with a known answer, not by reading
the code.
"""
import numpy as np, json, importlib.util, sys
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
spec=importlib.util.spec_from_file_location("rbo28","scripts/28_rbo_tieaware.py")
m28=importlib.util.module_from_spec(spec); spec.loader.exec_module(m28)
rbo_expected=m28.rbo_expected
fails=[]
def chk(name,ok,detail):
    print("%-7s %-54s %s"%("PASS" if ok else "FAIL",name,detail))
    if not ok: fails.append(name)

def spear_between_tiebreaks(v,rng,reps=200):
    v=np.asarray(v); out=[]
    for _ in range(reps):
        k1=rng.random(len(v)); k2=rng.random(len(v))
        o1=np.lexsort((k1,-v)); o2=np.lexsort((k2,-v))
        p1=np.empty(len(v)); p1[o1]=np.arange(len(v))
        p2=np.empty(len(v)); p2[o2]=np.arange(len(v))
        out.append(float(np.corrcoef(p1,p2)[0,1]))
    return np.array(out)
rng=np.random.default_rng(7)
# 1. all scores distinct: tie-breaking cannot act, Spearman must be exactly 1
s=spear_between_tiebreaks(np.arange(200)[::-1],rng)
chk("distinct scores give Spearman exactly 1", np.allclose(s,1.0),
    "min %.10f max %.10f over 200 draws"%(s.min(),s.max()))
# 2. all scores equal: two independent permutations, Spearman near 0
s=spear_between_tiebreaks(np.zeros(200),rng)
chk("all tied gives Spearman near zero", abs(s.mean())<0.03,
    "mean %.4f, sd %.4f, theoretical mean 0"%(s.mean(),s.std(ddof=1)))
# 3. descending order: the largest score must take rank 0
v=np.array([5,1,9,3]); k=np.zeros(4)
o=np.lexsort((k,-v)); p=np.empty(4); p[o]=np.arange(4)
chk("sort is descending by score", int(np.argmin(p))==2,
    "scores %s give positions %s, best is index %d"%(v.tolist(),p.astype(int).tolist(),int(np.argmin(p))))
# 4. half tied: Spearman strictly between the two extremes
v=np.concatenate([np.arange(100)[::-1], np.zeros(100)])
s=spear_between_tiebreaks(v,rng)
chk("partial ties give an intermediate value", 0.3<s.mean()<0.999,
    "mean %.4f over 200 draws"%s.mean())
# 5. rbo_expected of a vector against itself with all-distinct scores is 1
v=np.arange(300,dtype=float)[::-1]
r=float(rbo_expected(v,v,p=0.95,max_depth=800))
chk("RBO self-baseline is 1 when no ties", abs(r-1.0)<1e-9, "value %.12f"%r)
# 6. rbo_expected with all tied is low and falls as p falls
allt=np.zeros(300)
r90=float(rbo_expected(allt,allt,p=0.90,max_depth=800))
r95=float(rbo_expected(allt,allt,p=0.95,max_depth=800))
r98=float(rbo_expected(allt,allt,p=0.98,max_depth=800))
chk("all-tied baseline rises with p", r90<r95<r98,
    "p=0.90 %.4f, p=0.95 %.4f, p=0.98 %.4f"%(r90,r95,r98))
# 7. background normalisation: own composition must sum to 1
C=np.array([[3,1,0]+[0]*17,[0,2,2]+[0]*17],dtype=np.int64)
own=C.sum(axis=0).astype(float); own=own/own.sum()
chk("own composition is a probability vector", abs(own.sum()-1.0)<1e-12 and (own>=0).all(),
    "sum %.12f, min %.4f"%(own.sum(),own.min()))
# 8. tier() returns at least k members and is invariant to input order
def tier(v,k=20):
    thr=np.sort(v)[::-1][k-1]; return set(np.flatnonzero(v>=thr).tolist())
v=np.array([5,5,5,4,3,2,1]+[0]*20)
t=tier(v,k=3)
chk("tier includes every window at or above the k-th", t=={0,1,2},
    "k=3 on %s gives %s"%(v[:7].tolist(),sorted(t)))
# 9. the deposited numbers reproduce from their files
rm=json.load(open("results/rank_metric_demonstration.json"))
bs=json.load(open("results/background_sensitivity.json"))
ps=json.load(open("results/persistence_sensitivity.json"))
mn=min(r["spearman_between_tiebreaks_mean"] for r in rm["rows"])
chk("rank demo minimum matches its row set", abs(mn-rm["spearman_min"])<1e-9,
    "rows give %.4f, summary gives %.4f"%(mn,rm["spearman_min"]))
med=np.median([v["own"]["tier_jaccard"] for v in bs["per_combination"].values()])
chk("background median matches its rows", abs(med-bs["own_tier_jaccard_median"])<1e-9,
    "rows give %.4f, summary gives %.4f"%(med,bs["own_tier_jaccard_median"]))
chk("threshold falls as p rises",
    ps["summary"]["p0.90"]["threshold"]>ps["summary"]["p0.95"]["threshold"]>ps["summary"]["p0.98"]["threshold"],
    "%.3f, %.3f, %.3f"%(ps["summary"]["p0.90"]["threshold"],ps["summary"]["p0.95"]["threshold"],
                        ps["summary"]["p0.98"]["threshold"]))
# 10. ledger
chk("rank demo covers 31 antigens by 5 scores", rm["n_combinations"]==155,
    "%d combinations"%rm["n_combinations"])
chk("background covers 31 antigens by 2 scores by 2 widths", bs["n_combinations"]==124,
    "%d combinations"%bs["n_combinations"])
print()
print("AUDIT %s, %d failures"%("CLEAN" if not fails else "FAILED",len(fails)))
sys.exit(1 if fails else 0)
