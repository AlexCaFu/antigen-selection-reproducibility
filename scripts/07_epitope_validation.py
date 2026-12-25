"""Do conserved, stability-filtered windows coincide with experimentally
supported epitope regions in IEDB?

v2, 2026-11-18. Rewritten after an adversarial audit of v1 found that an
epitope record mapping to more than one reference accession for the same
protein was counted once per accession, inflating evidence density by 1.31x
for H and 1.93x for F. v2 counts each epitope record once per protein and
takes the position span from the first matching accession.
"""
import json, os, sys, numpy as np
RES, DATA = sys.argv[1], sys.argv[2]; rng = np.random.default_rng(7)
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
LEN={"H":617,"F":550}
REF={"H":["P08362.1","AAF85673.1","P06830.1"],"F":["P69353.1","P69355.1"]}
rec=json.load(open(os.path.join(DATA,"iedb_measles_raw.json")))
EPS=1e-12; K=20

def epitope_density(prot, positive_only=True, human_only=True):
    """Each epitope record contributes at most +1 per position."""
    d=np.zeros(LEN[prot]+2); used=0; spans=[]
    for x in rec:
        if x.get("structure_type")!="Linear peptide": continue
        if positive_only and "Positive" not in (x.get("qualitative_measures") or []): continue
        if human_only and "Homo sapiens (human)" not in (x.get("host_organism_names") or []): continue
        span=None
        for ref in REF[prot]:                                  # first matching accession only
            for a in (x.get("curated_source_antigens") or []):
                if a.get("accession")!=ref: continue
                s,e=a.get("starting_position"),a.get("ending_position")
                if s and e and 1<=s<=e<=LEN[prot]: span=(s,e); break
            if span: break
        if span is None: continue
        d[span[0]:span[1]+1]+=1; used+=1; spans.append(span)
    return d[1:LEN[prot]+1], used, spans

def load(prot):
    return np.array([[IDX[c] for c in l.rstrip("\n").split("\t")[2]]
                     for l in open(os.path.join(RES,"seqs_%s.txt"%prot))],dtype=np.uint8)
def onehot(X):
    n,L=X.shape; O=np.zeros((n,L,20),dtype=np.float32)
    O[np.arange(n)[:,None],np.arange(L)[None,:],X]=1.0; return O.reshape(n,L*20)
def modal(c,L,ntot): return c.reshape(-1,L,20).max(axis=2)/ntot
def winsc(mf,w):
    cs=np.cumsum(np.concatenate([np.zeros((mf.shape[0],1)),mf],axis=1),axis=1)
    return (cs[:,w:]-cs[:,:-w])/w
def winmean(v,w):
    cs=np.concatenate([[0.0],np.cumsum(v)]); return (cs[w:]-cs[:-w])/w
def tier(s,k=K):
    thr=np.sort(s)[::-1][k-1]; return np.where(s>=thr-EPS)[0]

OUT={}
for prot in ("H","F"):
    dens,used,spans = epitope_density(prot)
    dens_all,used_all,_ = epitope_density(prot, positive_only=False, human_only=False)
    X=load(prot); n,L=X.shape; O=onehot(X); B=1000
    mf_full=modal(O.sum(axis=0,keepdims=True),L,n)[0]
    mf_b=np.zeros((B,L),dtype=np.float32)
    for st in range(0,B,200):
        k=min(200,B-st); Wt=np.zeros((k,n),dtype=np.float32)
        for j in range(k): Wt[j]=np.bincount(rng.integers(0,n,n),minlength=n)
        mf_b[st:st+k]=modal(Wt@O,L,n)
    po={"iedb_records_used_positive_human":used,
        "iedb_records_used_unfiltered":used_all,
        "positions_covered_by_any_epitope_pct_unfiltered":round(100*float((dens_all>0).mean()),1),
        "positions_covered_by_any_epitope_pct_positive_human":round(100*float((dens>0).mean()),1),
        "evidence_density_mean":round(float(dens.mean()),3),
        "evidence_density_min":int(dens.min()),"evidence_density_max":int(dens.max())}
    for w in (9,15):
        s_full=winsc(mf_full[None,:],w)[0]; nW=len(s_full)
        s_b=winsc(mf_b,w)
        # windows that stay in the tier in >=95% of resamples
        inT=np.zeros(nW)
        for b_ in range(B):
            t=tier(s_b[b_]); inT[t]+=1
        inT/=B
        wdens=winmean(dens,w)
        T=tier(s_full); stable=np.where(inT>=0.95)[0]
        def test(sel,label):
            if len(sel)==0: return {"set":label,"n_windows":0}
            obs=float(wdens[sel].mean())
            null=np.array([wdens[rng.choice(nW,len(sel),replace=False)].mean() for _ in range(10000)])
            return {"set":label,"n_windows":int(len(sel)),
                    "mean_evidence_density":round(obs,3),
                    "background_mean":round(float(wdens.mean()),3),
                    "ratio_to_background":round(obs/float(wdens.mean()),3),
                    "permutation_p_two_sided":round(float(2*min((null>=obs).mean(),(null<=obs).mean())),4)}
        po["window_%d"%w]={"n_windows":nW,
            "tier_at_k20":test(T,"score-equivalence tier at k=20"),
            "stable_tier_95pct":test(stable,"windows retained in the tier in >=95% of resamples"),
            "stable_tier_size":int(len(stable)),
            "stable_tier_regions":[[int(i+1),int(i+w)] for i in stable[:40]]}
    OUT[prot]=po
json.dump(OUT,open(os.path.join(RES,"04_epitope_validation.json"),"w"),indent=2)
for p in ("H","F"):
    o=OUT[p]
    print("=====",p," IEDB records (positive,human):",o["iedb_records_used_positive_human"],
          " | coverage unfiltered %.1f%%  positive+human %.1f%%"%(
          o["positions_covered_by_any_epitope_pct_unfiltered"],
          o["positions_covered_by_any_epitope_pct_positive_human"]),
          " | density mean %.2f (min %d max %d)"%(o["evidence_density_mean"],o["evidence_density_min"],o["evidence_density_max"]))
    for w in (9,15):
        k=o["window_%d"%w]
        for key in ("tier_at_k20","stable_tier_95pct"):
            t=k[key]
            if t.get("n_windows"):
                print("   w=%2d %-50s n=%3d density %5.3f vs bg %5.3f ratio %5.3f p=%.4f"%(
                    w,t["set"],t["n_windows"],t["mean_evidence_density"],t["background_mean"],
                    t["ratio_to_background"],t["permutation_p_two_sided"]))
            else: print("   w=%2d %-50s n=0 (no window retained in >=95%% of resamples)"%(w,t["set"]))
