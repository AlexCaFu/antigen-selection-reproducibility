"""Cluster-aware inference for the association tests, with multiplicity control
and an equivalence test for the null arm.

Three problems with the inference as first reported, in descending order of
severity.

First, non-independence. The 62 antigen and width combinations were treated as
62 observations. They are not. Each antigen contributes two widths computed
from the same sequence set, and the antigens themselves fall into 14 virus
families, with six Flaviviridae and five Orthomyxoviridae among them. A p-value
computed as though there were 62 independent observations is anticonservative.

Second, accepting a null from a failure to reject. The claim that score
resolution does not predict the sampling term rested on p = 0.87. A large
p-value is not evidence of absence. An equivalence test is required.

Third, multiplicity. Several tests were reported without correction.

The design below addresses all three. The unit of observation is the antigen,
within a window width, so the two widths are separate tests rather than pooled
rows. The cluster is the virus family, verified against NCBI Taxonomy rather
than assumed; three assignments differ from the older names, since herpesvirus
species now sit in Orthoherpesviridae, rotavirus in Sedoreoviridae and rubella
virus in Matonaviridae. Uncertainty comes from a bootstrap that resamples
families, not antigens. A second analysis draws one antigen per family, giving
14 observations that are independent by construction, at the cost of power.
Holm correction is applied across the prespecified family of six tests.
Equivalence is assessed by two one-sided tests against a smallest effect size
of interest of 0.2 on the tau-b scale.
"""
import numpy as np, json, hashlib
from scipy.stats import kendalltau
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)

MASTER_SEED=42; B=10000; SESOI=0.20; ALPHA=0.05
E=json.load(open("results/panel_exact.json"))
Bs=json.load(open("results/rbo_self_baseline.json"))
TX=json.load(open("results/virus_family_taxonomy.json"))

def seed_for(*q):
    h=hashlib.sha256(("|".join(str(x) for x in (MASTER_SEED,)+q)).encode()).digest()
    return int.from_bytes(h[:8],"big")

ags=sorted(k for k,v in E.items() if not v.get("excluded"))
fam={a:TX[a]["family"] for a in ags}
fams=sorted(set(fam.values()))
members={f:[a for a in ags if fam[a]==f] for f in fams}

HYP=[("H1","distinct score fraction vs degeneracy term","deg"),
     ("H2","distinct score fraction vs sampling term","samp"),
     ("H3","distinct score fraction vs tier Jaccard","tj")]

def vals(w,key):
    x=[];y=[]
    for a in ags:
        b=Bs[a]["window_%d"%w]
        x.append(b["distinct_score_fraction"])
        y.append({"deg":b["degeneracy_gap"],"samp":b["sampling_gap"],
                  "tj":E[a]["full"]["window_%d"%w]["tier_jaccard_bootstrap_mean"]}[key])
    return np.array(x),np.array(y)

idx={a:i for i,a in enumerate(ags)}
res={"design":{"unit":"antigen within window width","n_antigens":len(ags),
  "clusters":"virus family from NCBI Taxonomy","n_families":len(fams),
  "family_sizes":{f:len(members[f]) for f in fams},
  "bootstrap_resamples":B,"sesoi_taub":SESOI,"alpha":ALPHA,
  "multiplicity":"Holm across the 6 prespecified tests"},"tests":{}}

print("Cluster bootstrap over %d virus families, %d resamples\n"%(len(fams),B))
print("%-4s %-5s %-44s %8s %18s %10s"%("test","width","hypothesis","tau_b","95% CI (cluster)","p_raw"))
raw=[]
for w in (9,15):
    for hid,hlab,key in HYP:
        x,y=vals(w,key)
        t0=kendalltau(x,y).statistic
        rng=np.random.default_rng(seed_for("clusterboot",w,key))
        bs=np.empty(B)
        for b in range(B):
            pick=rng.integers(0,len(fams),len(fams))
            sel=[idx[a] for j in pick for a in members[fams[j]]]
            bs[b]=kendalltau(x[sel],y[sel]).statistic
        bs=bs[np.isfinite(bs)]
        lo,hi=np.percentile(bs,[2.5,97.5]); lo90,hi90=np.percentile(bs,[5,95])
        p=2*min((bs<=0).mean(),(bs>=0).mean()); p=min(1.0,max(p,1.0/len(bs)))
        key_id="%s_w%d"%(hid,w)
        res["tests"][key_id]={"hypothesis":hlab,"width":w,"tau_b":round(float(t0),4),
          "ci95_cluster_bootstrap":[round(float(lo),4),round(float(hi),4)],
          "ci90_cluster_bootstrap":[round(float(lo90),4),round(float(hi90),4)],
          "p_raw_cluster_bootstrap":float(p),"n_bootstrap_finite":int(len(bs))}
        raw.append((key_id,p))
        print("%-4s %-5d %-44s %8.3f  [%6.3f,%6.3f] %10.2g"%(hid,w,hlab,t0,lo,hi,p))

# Holm across the prespecified family of six
order=sorted(raw,key=lambda t:t[1]); m=len(order); prev=0.0
print("\nHolm correction across %d prespecified tests"%m)
print("%-10s %10s %10s %10s"%("test","p_raw","p_holm","decision"))
for i,(k,p) in enumerate(order):
    ph=min(1.0,max(prev,(m-i)*p)); prev=ph
    res["tests"][k]["p_holm"]=float(ph)
    res["tests"][k]["reject_at_0.05"]=bool(ph<ALPHA)
    print("%-10s %10.2g %10.2g %10s"%(k,p,ph,"reject" if ph<ALPHA else "not rejected"))

# Equivalence: two one-sided tests against the SESOI, via the 90 percent interval
print("\nEquivalence testing against a smallest effect size of interest of %.2f on tau_b"%SESOI)
print("%-10s %18s %12s"%("test","90% CI (cluster)","verdict"))
for k,v in res["tests"].items():
    lo,hi=v["ci90_cluster_bootstrap"]
    eq = (lo>-SESOI) and (hi<SESOI)
    v["equivalent_to_negligible"]=bool(eq)
    print("%-10s  [%6.3f,%6.3f] %12s"%(k,lo,hi,"equivalent" if eq else "not equivalent"))

# One antigen per family: observations independent by construction
print("\nOne antigen per family, %d independent observations per draw, %d draws"%(len(fams),B//2))
print("%-10s %10s %18s %12s %12s"%("test","median tau","2.5-97.5 pct","median p","frac p<0.05"))
for w in (9,15):
    for hid,hlab,key in HYP:
        x,y=vals(w,key); k="%s_w%d"%(hid,w)
        rng=np.random.default_rng(seed_for("onepf",w,key))
        D=B//2; ts=np.empty(D); ps=np.empty(D)
        for d in range(D):
            sel=[idx[members[f][rng.integers(0,len(members[f]))]] for f in fams]
            r=kendalltau(x[sel],y[sel]); ts[d]=r.statistic; ps[d]=r.pvalue
        ok=np.isfinite(ts); ts=ts[ok]; ps=ps[ok]
        res["tests"][k]["one_per_family"]={
          "n_per_draw":len(fams),"draws":int(len(ts)),
          "median_tau_b":round(float(np.median(ts)),4),
          "tau_b_pct_2_5_97_5":[round(float(np.percentile(ts,2.5)),4),round(float(np.percentile(ts,97.5)),4)],
          "median_p":float(np.median(ps)),"fraction_p_below_0.05":round(float((ps<0.05).mean()),4)}
        o=res["tests"][k]["one_per_family"]
        print("%-10s %10.3f  [%6.3f,%6.3f] %12.2g %12.3f"%(k,o["median_tau_b"],
              o["tau_b_pct_2_5_97_5"][0],o["tau_b_pct_2_5_97_5"][1],o["median_p"],o["fraction_p_below_0.05"]))

json.dump(res,open("results/cluster_aware_inference.json","w"),indent=2)
print("\nwritten results/cluster_aware_inference.json")
