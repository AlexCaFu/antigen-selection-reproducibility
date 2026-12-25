"""Adversarial audit of the operating threshold, script 47.

Each defect class is checked by an executed test, not by reading the code.
"""
import numpy as np, json
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
M=json.load(open("results/multiscore.json"))
TX=json.load(open("results/virus_family_taxonomy.json"))
SC=["modal","shannon","relent","jsd","blosum"]; W=9; HI,LO,CONF=0.8,0.5,0.95
ags=sorted(k for k,v in M.items() if not v.get("excluded"))
R=json.load(open("results/operating_threshold.json"))
fails=[]
def chk(name,ok,detail):
    print("%-7s %-46s %s"%("PASS" if ok else "FAIL",name,detail))
    if not ok: fails.append(name)
def pairs(sel):
    x=[];y=[]
    for a in sel:
        for s in SC:
            w=M[a]["scores"][s]["window_%d"%W]
            x.append(w["distinct_score_fraction"]); y.append(w["rbo_self_baseline"])
    return np.array(x),np.array(y)
x0,y0=pairs(ags)
def thr(x,y,grid,minn=5):
    for t in grid:
        m=x>=t
        if m.sum()>=minn and (y[m]>=HI).mean()>=CONF: return float(t)
    return float("nan")
# 1. grid resolution
t005=thr(x0,y0,np.round(np.arange(0,1.001,0.005),3))
t001=thr(x0,y0,np.round(np.arange(0,1.0001,0.001),3))
chk("grid step 0.005 vs 0.001", abs(t005-t001)<=0.005,
    "0.005 grid %.3f, 0.001 grid %.3f, difference %.3f"%(t005,t001,abs(t005-t001)))
# 2. the threshold is a real data value, not a grid artefact
near=x0[(x0>=t001-0.002)&(x0<=t001+0.002)]
chk("threshold sits at an observed value", len(near)>0,
    "%d observed distinct score fractions within 0.002 of %.3f"%(len(near),t001))
# 3. minimum cell count
tm=[thr(x0,y0,np.round(np.arange(0,1.001,0.005),3),minn=k) for k in (3,5,10,20)]
chk("minimum cell count 3,5,10,20", len(set(tm))==1,
    "thresholds %s"%["%.3f"%v for v in tm])
# 4. ledger: every antigen and score accounted for, none counted twice
chk("ledger", len(x0)==len(ags)*len(SC)==R["n_combinations"],
    "%d antigens x %d scores = %d, recorded %d"%(len(ags),len(SC),len(ags)*len(SC),R["n_combinations"]))
chk("no duplicate antigen", len(set(ags))==len(ags), "%d distinct of %d"%(len(set(ags)),len(ags)))
# 5. the reported proportion at the threshold is reproducible by hand
m=x0>=R["rule1_threshold"]; prop=(y0[m]>=HI).mean()
chk("proportion at reported threshold >= 0.95", prop>=CONF,
    "%d of %d qualify, %.4f have baseline >= %.1f"%(int(m.sum()),len(x0),prop,HI))
# 6. the threshold is the smallest such value: one grid step below must fail
tb=R["rule1_threshold"]-0.005; mb=x0>=tb
chk("smallest qualifying threshold", (y0[mb]>=HI).mean()<CONF,
    "at %.3f the proportion is %.4f, below %.2f"%(tb,(y0[mb]>=HI).mean(),CONF))
# 7. clustering: families partition the antigens exactly once
fam={a:TX[a]["family"] for a in ags}; fams=sorted(set(fam.values()))
tot=sum(len([a for a in ags if fam[a]==f]) for f in fams)
chk("families partition the panel", tot==len(ags) and len(fams)==R["n_families"],
    "%d families covering %d antigens"%(len(fams),tot))
# 8. no score is silently coerced or missing
miss=[(a,s) for a in ags for s in SC if "rbo_self_baseline" not in M[a]["scores"][s]["window_%d"%W]]
chk("no missing baseline field", not miss, "%d missing"%len(miss))
chk("all values finite and in range", bool(np.all(np.isfinite(x0))and np.all(np.isfinite(y0))
    and np.all((x0>=0)&(x0<=1))and np.all((y0>=0)&(y0<=1))),
    "x in [%.3f, %.3f], y in [%.3f, %.3f]"%(x0.min(),x0.max(),y0.min(),y0.max()))
# 9. seed dependence of the bootstrap interval
import hashlib
def seed(*p): return int.from_bytes(hashlib.sha256("|".join(map(str,p)).encode()).digest()[:8],"big")
grid=np.round(np.arange(0,1.001,0.005),3)
members={f:[a for a in ags if fam[a]==f] for f in fams}
los=[];his=[]
for rep in range(3):
    rng=np.random.default_rng(seed("audit",rep)); b=np.empty(2000)
    for i in range(2000):
        sel=[a for j in rng.integers(0,len(fams),len(fams)) for a in members[fams[j]]]
        xx,yy=pairs(sel); b[i]=thr(xx,yy,grid)
    b=b[np.isfinite(b)]; los.append(np.percentile(b,2.5)); his.append(np.percentile(b,97.5))
chk("bootstrap interval stable across seeds", (max(los)-min(los))<=0.01 and (max(his)-min(his))<=0.01,
    "lower %s upper %s"%(["%.3f"%v for v in los],["%.3f"%v for v in his]))
# 10. direction: the rule must not hold if baseline is shuffled against resolution
rng=np.random.default_rng(seed("perm")); worse=0
for _ in range(2000):
    yp=rng.permutation(y0)
    tp=thr(x0,yp,grid)
    if np.isfinite(tp) and tp<=R["rule1_threshold"]: worse+=1
chk("rule not reproduced by chance pairing", worse/2000<0.05,
    "%.4f of 2000 permutations give a threshold at or below %.3f"%(worse/2000,R["rule1_threshold"]))
print()
print("AUDIT %s, %d failures"%("CLEAN" if not fails else "FAILED",len(fails)))
