"""Minimum detectable association, given the number of independent clusters.

The equivalence test against a smallest effect size of interest of 0.2 did not
pass for the sampling-term hypothesis, so the absence of a detected association
cannot be reported as the absence of an association. This script states what
the design could have detected. Bivariate data are simulated from a Gaussian
copula, for which Kendall tau and the Gaussian correlation are related by
tau = (2/pi) arcsin(rho). Power is the proportion of simulated datasets in
which the exact Kendall test rejects, at the nominal level and at the
Holm-adjusted level for the first of six ordered tests.
"""
import numpy as np, json
from scipy.stats import kendalltau, norm
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
RNG=np.random.default_rng(42); R=4000
def power(n,tau,alpha):
    rho=np.sin(np.pi*tau/2); hit=0
    L=np.array([[1.0,0.0],[rho,np.sqrt(max(1e-12,1-rho**2))]])
    for _ in range(R):
        z=RNG.standard_normal((2,n)); xy=L@z
        if kendalltau(xy[0],xy[1]).pvalue<alpha: hit+=1
    return hit/R
out={"simulations":R,"copula":"Gaussian, tau = (2/pi) arcsin(rho)"}
for n,label in [(14,"one antigen per family"),(31,"all antigens, ignoring clustering")]:
    rows=[]
    print("\n%s, n = %d"%(label,n))
    print("%8s %12s %16s"%("tau","power a=0.05","power a=0.0083"))
    for tau in (0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8):
        p1=power(n,tau,0.05); p2=power(n,tau,0.05/14)   # the declared family is fourteen, AUDIT.md 39
        rows.append({"tau":tau,"power_alpha_0.05":p1,"power_alpha_holm_first":p2})
        print("%8.1f %12.3f %16.3f"%(tau,p1,p2))
    # minimum detectable tau at 80 per cent power, by interpolation on the grid
    for key,lab in (("power_alpha_0.05","0.05"),("power_alpha_holm_first","0.0036")):
        mdt=None
        for i in range(1,len(rows)):
            a,b=rows[i-1],rows[i]
            if a[key]<0.8<=b[key]:
                mdt=a["tau"]+(0.8-a[key])*(b["tau"]-a["tau"])/(b[key]-a[key]); break
        print("  minimum detectable tau at 80%% power, alpha %s: %s"%(lab,
              ("%.2f"%mdt) if mdt else "above 0.8"))
        out.setdefault("min_detectable_tau_80pct",{})["n%d_alpha_%s"%(n,lab)]=(round(float(mdt),3) if mdt else None)
    out.setdefault("curves",{})["n%d"%n]=rows
json.dump(out,open("results/power_analysis.json","w"),indent=2)
print("\nwritten results/power_analysis.json")
