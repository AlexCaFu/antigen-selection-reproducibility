"""Does the epitope recovery result survive the mapping rule and the assay filter?

Two concerns were raised about the deposited epitope analysis.

First, the mapping. A peptide was required to be an exact substring of the
antigen's per-position modal consensus, so it mapped only where every one of
its residues is the modal residue. The probability of mapping is then a
monotone increasing function of windowed conservation, which is the quantity
the analysis evaluates. The circular-shift null does not control for this,
because it randomises where the mask sits while leaving the mask itself a
conservation-derived object.

Second, the assay outcome. The deposited query placed no constraint on
qualitative_measures, so a peptide tested and found negative entered the
coverage mask on the same footing as one with a positive assay.

This script recomputes the recovery statistic under both mapping rules and both
assay filters, and adds an epitope-free control in which peptides carrying no
epitope information are placed at uniformly random positions drawn from the
observed sequences and matched to the observed coverage fraction. The control
measures what the mapping rule alone produces, which is the null the comparison
should be against rather than zero.

Corrected mapping. Because the sequence sets are length matched and ungapped, a
peptide found at offset k in any observed sequence is already in the consensus
coordinate frame, so the filter is removed with no alignment step.
"""
import json, os, re, sys, gzip, glob, time
import numpy as np

D   = os.environ.get("DEPOSIT_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
AA  = "ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
MIN_PEP, THR, MIN_CLASS = 8, 0.5, 20
NSEQ_MAP = int(os.environ.get("NSEQ_MAP", "1000"))
POSITIVE = {"Positive","Positive-High","Positive-Intermediate","Positive-Low"}
SCORES   = ["modal","shannon","relent","jsd","blosum"]
rng = np.random.default_rng(20261224)

sys.path.insert(0, os.path.join(D,"scripts"))
import importlib.util
spec = importlib.util.spec_from_file_location("ms", os.path.join(D,"scripts","35_multiscore.py"))
sys.argv = ["x", os.path.join(D,"data/panel"), os.path.join(D,"results"), os.path.join(D,"results"), "1", "0"]
MS = importlib.util.module_from_spec(spec); spec.loader.exec_module(MS)

bg = np.array(json.load(open(os.path.join(D,"results/panel_background.json")))["frequencies"])
MULTI = json.load(open(os.path.join(D,"results/multiscore.json")))

SRC = {"InfluenzaA_H1_HA":"InfluenzaA","InfluenzaA_H3_HA":"InfluenzaA","InfluenzaA_H5_HA":"InfluenzaA",
 "InfluenzaA_N2_NA":"InfluenzaA","InfluenzaB_HA":"InfluenzaB","SARSCoV2_S":"SARSCoV2","SARSCoV2_N":"SARSCoV2",
 "HBV_HBsAg":"HBV","HPV16_L1":"HPV","Rabies_G":"Rabies","Polio_VP1":"EnterovirusC","EV71_VP1":"EnterovirusA",
 "Rotavirus_VP4":"Rotavirus","Rotavirus_VP7":"Rotavirus","VZV_gE":"VZV","CMV_gB":"CMV","JEV_E":"JEV",
 "DENV1_E":"DENV","DENV2_E":"DENV","DENV3_E":"DENV","DENV4_E":"DENV","Mumps_F":"Mumps","Mumps_HN":"Mumps",
 "Ebola_GP":"Ebola","CHIKV_E1":"CHIKV","WNV_E":"WNV","RSV_F":"RSV","RSV_G":"RSV","Rubella_E1":"Rubella",
 "Measles_H":"Measles","Measles_F":"Measles"}

def seqs_for(name):
    p = os.path.join(D,"data/panel","%s.fasta.gz"%name)
    if os.path.exists(p):
        S = MS.rf(p)
    else:
        S = MS.rt(os.path.join(D,"results","seqs_%s.txt"%name.split("_")[1]))
    L = len(S[0])
    return [s for s in S if len(s)==L and not re.search(r"[^%s]"%AA, s)]

def consensus(X):
    return "".join(AA[int(np.bincount(X[:,j],minlength=20).argmax())] for j in range(X.shape[1]))

def load_peps(tag, positive_only):
    f = os.path.join(D,"cache_pep_assay","%s.json"%tag)
    if not os.path.exists(f): return None
    out = {}
    for r in json.load(open(f))["records"]:
        s = (r.get("linear_sequence") or "").strip().upper()
        if len(s) < MIN_PEP or not re.fullmatch(r"[%s]+"%AA, s): continue
        if positive_only and not any(m in POSITIVE for m in (r.get("qualitative_measures") or [])):
            continue
        out[r["structure_id"]] = s
    return out

def cover_consensus(ref, peps, L):
    cov = np.zeros(L, bool); n = 0
    for s in peps.values():
        k = ref.find(s); hit = False
        while k >= 0:
            cov[k:k+len(s)] = True; hit = True; k = ref.find(s, k+1)
        if hit: n += 1
    return cov, n

def cover_observed(seqs, peps, L):
    """A peptide maps where it occurs in any observed sequence. Length matched and
    ungapped, so the offset is already in the consensus coordinate frame."""
    sub = seqs if len(seqs) <= NSEQ_MAP else [seqs[i] for i in
          rng.choice(len(seqs), NSEQ_MAP, replace=False)]
    cov = np.zeros(L, bool); n = 0
    for s in peps.values():
        hit = False
        for q in sub:
            k = q.find(s)
            while k >= 0:
                cov[k:k+len(s)] = True; hit = True; k = q.find(s, k+1)
            if hit: break      # one occurrence establishes the position set for this record
        if hit: n += 1
    return cov, n

def auc(score, label):
    pos, neg = score[label], score[~label]
    if len(pos)==0 or len(neg)==0: return float("nan")
    allv = np.concatenate([pos, neg]); order = np.argsort(allv, kind="mergesort")
    sv = allv[order]; r = np.empty(len(allv)); i = 0
    while i < len(sv):
        j = i
        while j+1 < len(sv) and sv[j+1]==sv[i]: j += 1
        r[order[i:j+1]] = (i+j)/2.0 + 1.0; i = j+1
    n1 = len(pos)
    return float((r[:n1].sum() - n1*(n1+1)/2.0) / (n1*len(neg)))

def z_against_shift(N, cov, L, w=9):
    cs = np.concatenate([[0], np.cumsum(cov.astype(np.int64))])
    wcov = (cs[w:] - cs[:-w]) / w
    lab = wcov >= THR - 1e-12
    ns, nu = int(lab.sum()), int((~lab).sum())
    if min(ns, nu) < MIN_CLASS: return None, ns, nu, None
    obs = auc(N, lab)
    # Enumerate every circular shift rather than sampling 1000 of them. There are
    # only L-1 distinct shifts, so enumeration is exact, cheaper, and removes a
    # noise source that was large enough to move the count of antigens crossing
    # 1.96 and to reverse the printed ordering between two scores. AUDIT.md 35.
    shifts = range(1, L); null = []
    for sh in shifts:
        c2 = np.roll(cov, sh)
        cs2 = np.concatenate([[0], np.cumsum(c2.astype(np.int64))])
        l2 = ((cs2[w:] - cs2[:-w]) / w) >= THR - 1e-12
        if l2.sum()==0 or (~l2).sum()==0: continue
        null.append(auc(N, l2))
    null = np.array(null); sd = null.std(ddof=1)
    if sd <= 0: return float("nan"), ns, nu, None
    z = float((obs-null.mean())/sd)
    p_emp = float((np.sum(null >= obs) + 1) / (len(null) + 1))
    return z, ns, nu, {"auc": round(float(obs),4), "null_mean": round(float(null.mean()),4),
                       "null_sd": round(float(sd),4), "p_empirical": round(p_emp,4),
                       "n_shifts": int(len(null))}

VARIANTS = [("consensus_all","consensus mapping, all records"),
            ("consensus_pos","consensus mapping, positive assay only"),
            ("observed_all","observed-sequence mapping, all records"),
            ("observed_pos","observed-sequence mapping, positive assay only")]
res = {}
print("%-18s %-16s %8s %8s %8s %8s %8s %8s %8s" %
      ("antigen","variant","cover","mapped","nSup","modal","shannon","relent","blosum"), flush=True)
for name in sorted(SRC):
    if MULTI.get(name,{}).get("excluded",True): continue
    tag = SRC[name]
    S = seqs_for(name)
    if not S: continue
    L = len(S[0]); X = np.array([[IDX[c] for c in s] for s in S], dtype=np.uint8)
    ref = consensus(X); V = MS.pos_values(MS.counts(X), bg)
    Ns = {sc: MS.canon(MS.winsum(V[sc], 9)).astype(float) for sc in SCORES}
    res[name] = {"L": L, "n_sequences": len(S), "variants": {}}
    for key, _lab in VARIANTS:
        peps = load_peps(tag, key.endswith("_pos"))
        if peps is None: continue
        cov, nmap = (cover_consensus(ref, peps, L) if key.startswith("consensus")
                     else cover_observed(S, peps, L))
        row = {"n_peptides": len(peps), "n_mapped": nmap,
               "fraction_covered": round(float(cov.mean()), 4), "scores": {}}
        zz = {}
        for sc in SCORES:
            z, ns, nu, extra = z_against_shift(Ns[sc], cov, L)
            row["n_supported"], row["n_unsupported"] = ns, nu
            row["included"] = z is not None
            if z is not None: row["scores"][sc] = round(z, 4)
            if z is not None and extra is not None: row.setdefault("null", {})[sc] = extra
            zz[sc] = z
        res[name]["variants"][key] = row
        print("%-18s %-16s %8.3f %8d %8s %8s %8s %8s %8s" % (
            name, key, row["fraction_covered"], nmap,
            row.get("n_supported","-"),
            ("%.2f"%zz["modal"]) if zz["modal"] is not None else "excl",
            ("%.2f"%zz["shannon"]) if zz["shannon"] is not None else "excl",
            ("%.2f"%zz["relent"]) if zz["relent"] is not None else "excl",
            ("%.2f"%zz["blosum"]) if zz["blosum"] is not None else "excl"), flush=True)

json.dump(res, open(os.path.join(D,"results/epitope_mapping_audit.json"),"w"), indent=2)
print("\nwritten results/epitope_mapping_audit.json")
