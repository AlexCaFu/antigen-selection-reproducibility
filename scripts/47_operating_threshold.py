"""An operating rule: below what score resolution is an ordered list unsafe?

The manuscript shows that score resolution predicts how much an ordered
shortlist loses to tie-breaking. A reader can use that only if it comes with a
number. This script derives one directly from the data rather than by fitting
a curve, so the rule inherits no functional form.

For a grid of candidate thresholds t on the distinct score fraction, two
quantities are computed over all antigen and score combinations at width 9.
The sufficiency of t is the proportion of combinations at or above t whose
tie-breaking baseline is at least 0.8, that is, whose ordered list retains at
least four fifths of its top-weighted agreement under tie-breaking alone. The
smallest t at which that proportion reaches 0.95 is the reportable threshold.
The converse is also computed: the largest t below which the baseline is below
0.5 in at least 0.95 of combinations, which marks the region where an ordered
list should not be reported at all.

Uncertainty comes from the same cluster bootstrap used elsewhere, resampling
the 14 virus families, so the threshold is reported with an interval rather
than as a point.
"""
import numpy as np, json, hashlib, itertools
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
M=json.load(open("results/multiscore.json"))
TX=json.load(open("results/virus_family_taxonomy.json"))
SC=["modal","shannon","relent","jsd","blosum"]
W=9; HI,LO,CONF=0.8,0.5,0.95; B=10000
ags=sorted(k for k,v in M.items() if not v.get("excluded"))
fam={a:TX[a]["family"] for a in ags}; fams=sorted(set(fam.values()))
members={f:[a for a in ags if fam[a]==f] for f in fams}
def seed(*p): return int.from_bytes(hashlib.sha256("|".join(map(str,(42,)+p)).encode()).digest()[:8],"big")
def pairs(sel):
    x=[];y=[]
    for a in sel:
        for s in SC:
            w=M[a]["scores"][s]["window_%d"%W]
            x.append(w["distinct_score_fraction"]); y.append(w["rbo_self_baseline"])
    return np.array(x),np.array(y)
GRID=np.round(np.arange(0.00,1.001,0.005),3)
def thr_sufficient(sel):
    x,y=pairs(sel)
    for t in GRID:
        m=x>=t
        if m.sum()>=5 and (y[m]>=HI).mean()>=CONF: return float(t)
    return float("nan")
def thr_unsafe(sel):
    x,y=pairs(sel)
    best=float("nan")
    for t in GRID:
        m=x<t
        if m.sum()>=5 and (y[m]<LO).mean()>=CONF: best=float(t)
    return best
x0,y0=pairs(ags)
t_hi=thr_sufficient(ags); t_lo=thr_unsafe(ags)
print("Combinations at width 9: %d (%d antigens x %d scores)"%(len(x0),len(ags),len(SC)))
print()
print("Rule 1. Smallest distinct score fraction at or above which the tie-breaking")
print("        baseline is at least %.1f in at least %d per cent of combinations."%(HI,CONF*100))
print("        threshold = %.3f"%t_hi)
m=x0>=t_hi
print("        at that threshold: %d of %d combinations qualify, %.1f per cent have baseline >= %.1f"%(
      m.sum(),len(x0),100*(y0[m]>=HI).mean(),HI))
print()
print("Rule 2. Largest distinct score fraction below which the baseline is under")
print("        %.1f in at least %d per cent of combinations."%(LO,CONF*100))
print("        threshold = %.3f"%t_lo)
m2=x0<t_lo
print("        below it: %d combinations, %.1f per cent have baseline < %.1f"%(
      m2.sum(),100*(y0[m2]<LO).mean(),LO))
print()
rng=np.random.default_rng(seed("threshold"))
bh=np.empty(B); bl=np.empty(B)
for b in range(B):
    pick=rng.integers(0,len(fams),len(fams))
    sel=[a for j in pick for a in members[fams[j]]]
    bh[b]=thr_sufficient(sel); bl[b]=thr_unsafe(sel)
bh=bh[np.isfinite(bh)]; bl=bl[np.isfinite(bl)]
ci_h=[float(np.percentile(bh,2.5)),float(np.percentile(bh,97.5))]
ci_l=[float(np.percentile(bl,2.5)),float(np.percentile(bl,97.5))]
print("Cluster bootstrap over %d virus families, %d resamples"%(len(fams),B))
print("  rule 1 threshold %.3f, 95%% CI %.3f to %.3f (%d finite resamples)"%(t_hi,ci_h[0],ci_h[1],len(bh)))
print("  rule 2 threshold %.3f, 95%% CI %.3f to %.3f (%d finite resamples)"%(t_lo,ci_l[0],ci_l[1],len(bl)))
print()
n_below=int((x0<t_hi).sum())
print("Of the %d combinations, %d (%.1f per cent) fall below the rule 1 threshold"%(
      len(x0),n_below,100*n_below/len(x0)))
for s in SC:
    xs=np.array([M[a]["scores"][s]["window_%d"%W]["distinct_score_fraction"] for a in ags])
    print("   %-9s %2d of %d antigens below threshold"%(s,int((xs<t_hi).sum()),len(ags)))
# The three quantities the threshold sentence rests on: how many combinations qualify at the
# threshold, what proportion of those hold the high baseline, and what that proportion becomes one
# grid step lower. They were present in an earlier deposited result file but emitted by no script,
# so the manuscript's "132 of the 155", "0.955" and "0.947" did not trace to deposited code.
# AUDIT.md 59.
_q   = x0 >= t_hi
_nq  = int(_q.sum())
_hold= float((y0[_q] >= HI).mean()) if _nq else float("nan")
_step= round(t_hi - 0.005, 3)
_q2  = x0 >= _step
_hold2 = float((y0[_q2] >= HI).mean()) if int(_q2.sum()) else float("nan")
print("At the rule 1 threshold %.3f, %d of %d combinations qualify and %.4f of them hold a baseline"
      " of at least %.2f; one grid step lower (%.3f) that proportion is %.4f"
      % (t_hi, _nq, len(x0), _hold, HI, _step, _hold2))

json.dump({"width":W,"baseline_high":HI,"baseline_low":LO,"confidence":CONF,
 "n_at_or_above_rule1":_nq,
 "proportion_meeting_high_baseline_at_threshold":round(_hold,4),
 "grid_step_below_rule1":_step,
 "proportion_one_grid_step_below":round(_hold2,4),
 "n_combinations":int(len(x0)),"rule1_threshold":t_hi,"rule1_ci95":ci_h,
 "rule2_threshold":t_lo,"rule2_ci95":ci_l,"bootstrap":B,"n_families":len(fams),
 "n_below_rule1":n_below,
 "per_score_below_rule1":{s:int((np.array([M[a]["scores"][s]["window_%d"%W]["distinct_score_fraction"] for a in ags])<t_hi).sum()) for s in SC}},
 open("results/operating_threshold.json","w"),indent=2)
print("\nwritten results/operating_threshold.json")
