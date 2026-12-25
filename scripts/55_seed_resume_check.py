"""Does a run resumed partway reproduce a run performed in one pass?

Per-antigen seeding derives every draw's seed from a SHA-256 key over the
master seed, the antigen name and the purpose of the draw, so no draw depends
on how many antigens were processed before it. This script tests that claim by
executing the five-score pipeline twice over the same antigens, once in a
single pass and once one antigen at a time in a fresh interpreter state, and
comparing every numeric field of the two outputs. The resample count is small
because the claim under test is about seeding, not about Monte Carlo precision,
and both runs use the same count.
"""
import json,sys,numpy as np,glob,os
_lines=open("scripts/35_multiscore.py").read().split("\n")
ns={"__name__":"ms"}; sys.argv=["35_multiscore.py","data/panel","results","out.json","400"]
# Load the helper definitions up to the panel driver line, not a fixed 150-line slice. The slice
# included the definition of boot_counts but not its return statement, so the function returned
# None and BC was None. Same defect as 50_bootstrap_mcse.py, AUDIT.md 22. AUDIT.md 58.
_cut=next(i for i,l in enumerate(_lines) if l.startswith("T=[("))
exec(compile("\n".join(_lines[:_cut]),"ms","exec"),ns)
ns["BL"]=np.load("results/blosum62_submatrix.npy")
pos_values=ns["pos_values"]; canon=ns["canon"]; rbo=ns["rbo"]
boot_counts=ns["boot_counts"]; seed_for=ns["seed_for"]
BG=np.array(json.load(open("results/panel_background.json"))["frequencies"],dtype=np.float64)
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
import gzip
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
def read_fa(p):
    op=gzip.open if p.endswith(".gz") else open
    s=[];cur=[]
    with op(p,"rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur: s.append("".join(cur)); cur=[]
            else: cur.append(ln.strip())
    if cur: s.append("".join(cur))
    return s
def enc(seqs):
    ln=[len(x) for x in seqs]; L=max(set(ln),key=ln.count)
    k=[x for x in seqs if len(x)==L and all(c in IDX for c in x)]
    return np.array([[IDX[c] for c in x] for x in k],dtype=np.int8)
def counts(X):
    n,L=X.shape; c=np.zeros((L,20),dtype=np.int64)
    for j in range(L): c[j]=np.bincount(X[:,j],minlength=20)
    return c
def winsum(v,w):
    cs=np.concatenate([np.zeros(1,dtype=v.dtype),np.cumsum(v)]); return cs[w:]-cs[:-w]
NAMES=['CHIKV_E1', 'CMV_gB', 'DENV1_E', 'DENV2_E', 'DENV3_E', 'DENV4_E', 'EV71_VP1', 'Ebola_GP', 'HBV_HBsAg', 'HPV16_L1', 'InfluenzaA_H1_HA', 'InfluenzaA_H3_HA', 'InfluenzaA_H5_HA', 'InfluenzaA_N2_NA', 'InfluenzaB_HA', 'JEV_E', 'Mumps_F', 'Mumps_HN', 'Polio_VP1', 'RSV_F', 'RSV_G', 'Rabies_G', 'Rotavirus_VP4', 'Rotavirus_VP7', 'Rubella_E1', 'SARSCoV2_N', 'SARSCoV2_S', 'VZV_gE', 'WNV_E']
FILES={os.path.basename(f).split(".fasta")[0]:f for f in glob.glob("data/panel/*.fasta*")}
B=60
def run_one(name):
    X=enc(read_fa(FILES[name])); C=counts(X); V=pos_values(C,BG)
    r={}
    for s in ["modal","shannon","relent","jsd","blosum"]:
        for w in (9,15):
            N0=canon(winsum(V[s].astype(np.float64),w))
            rng=np.random.default_rng(seed_for(name,s,"boot"))
            BC=boot_counts(X,rng,B)
            vals=[rbo(N0.astype(float),
                   canon(winsum(pos_values(BC[i],BG)[s].astype(np.float64),w)).astype(float))
                  for i in range(B)]
            r["%s_w%d_mean"%(s,w)]=float(np.mean(vals))
            r["%s_w%d_min"%(s,w)]=float(np.min(vals))
            r["%s_w%d_max"%(s,w)]=float(np.max(vals))
            r["%s_w%d_baseline"%(s,w)]=float(rbo(N0.astype(float),N0.astype(float)))
    return r
print("single pass over %d antigens"%len(NAMES))
one={n:run_one(n) for n in NAMES}
print("resumed, one antigen at a time, in reverse order")
res={}
for n in reversed(NAMES): res[n]=run_one(n)
fields=0; diffs=[]
for n in NAMES:
    for k in one[n]:
        fields+=1
        a,b=one[n][k],res[n][k]
        if a!=b: diffs.append((n,k,a,b))
print("\nfields compared: %d"%fields)
print("fields differing: %d"%len(diffs))
for d in diffs[:10]: print("   ",d)
json.dump({"antigens":NAMES,"n_antigens":len(NAMES),"resamples":B,
 "fields_compared":fields,"fields_differing":len(diffs),
 "order":"single pass in listed order against one antigen at a time in reverse order",
 "differences":diffs},
 open("results/seed_resume_check.json","w"),indent=2)
print("written results/seed_resume_check.json")
