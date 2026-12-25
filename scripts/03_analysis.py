"""Stability of conservation-based window ranking in measles H and F.

v2, 2026-11-18. Rewritten after an adversarial audit of v1 found that
conservation scores are heavily tied (for F 9-mers all 20 of the nominal
'top 20' share one score, with 25 windows tied at that value), so any metric
computed on rank position was partly an artifact of arbitrary tie-breaking.
v2 reports tie structure explicitly, computes Kendall tau-b on scores rather
than on tie-broken ranks, and replaces top-k overlap with the Jaccard index
of score-equivalence tiers, which is invariant to tie-breaking.
"""
import numpy as np, json, sys, os, csv
from scipy.stats import kendalltau
RES = sys.argv[1]; rng = np.random.default_rng(42)
AA = "ACDEFGHIKLMNPQRSTVWY"; IDX = {a: i for i, a in enumerate(AA)}
B, NSUB, K, EPS = 1000, 100, 20, 1e-12

def load(prot):
    gt, seqs = [], []
    for line in open(os.path.join(RES, "seqs_%s.txt" % prot)):
        _, g, s = line.rstrip("\n").split("\t"); gt.append(g); seqs.append(s)
    return np.array(gt), np.array([[IDX[c] for c in s] for s in seqs], dtype=np.uint8)
def onehot(X):
    n, L = X.shape; O = np.zeros((n, L, 20), dtype=np.float32)
    O[np.arange(n)[:, None], np.arange(L)[None, :], X] = 1.0; return O.reshape(n, L * 20)
def modal(counts, L, ntot): return counts.reshape(-1, L, 20).max(axis=2) / ntot
def winsc(mf, w):
    cs = np.cumsum(np.concatenate([np.zeros((mf.shape[0], 1)), mf], axis=1), axis=1)
    return (cs[:, w:] - cs[:, :-w]) / w
def tier(s, k=K):
    """Score-equivalence tier: every window scoring at least as well as the
    k-th best. Invariant to how ties are broken."""
    thr = np.sort(s)[::-1][k - 1]
    return set(np.where(s >= thr - EPS)[0].tolist())
def jac(a, b): return len(a & b) / len(a | b) if (a or b) else 1.0

OUT = {}
for prot in ("H", "F"):
    gt, X = load(prot); n, L = X.shape; O = onehot(X)
    cnt_full = O.sum(axis=0, keepdims=True)
    mf_full = modal(cnt_full, L, n)[0]
    p = cnt_full.reshape(L, 20) / n
    with np.errstate(divide="ignore", invalid="ignore"):
        ent = -np.where(p > 0, p * np.log2(p), 0.0).sum(axis=1)
    uq = np.unique(X, axis=0)
    po = {"n": int(n), "L": int(L), "n_unique": int(uq.shape[0]),
          "invariant_positions": int((mf_full >= 1).sum()),
          "invariant_pct": round(100 * float((mf_full >= 1).mean()), 2),
          "mean_entropy_bits": round(float(ent.mean()), 4),
          "median_entropy_bits": round(float(np.median(ent)), 4),
          "positions_entropy_gt_0p5_bits": int((ent > 0.5).sum())}
    np.savetxt(os.path.join(RES, "entropy_%s.csv" % prot),
               np.c_[np.arange(1, L + 1), ent, mf_full], delimiter=",",
               header="position,shannon_entropy_bits,modal_residue_frequency",
               comments="", fmt="%.6f")
    mf_b = np.zeros((B, L), dtype=np.float32)
    for st in range(0, B, 200):
        k = min(200, B - st); Wt = np.zeros((k, n), dtype=np.float32)
        for j in range(k): Wt[j] = np.bincount(rng.integers(0, n, n), minlength=n)
        mf_b[st:st + k] = modal(Wt @ O, L, n)
    for w in (9, 15):
        s_full = winsc(mf_full[None, :], w)[0]; nW = len(s_full)
        T_full = tier(s_full)
        uniq_scores = np.unique(np.round(s_full, 12))
        top_sorted = np.sort(s_full)[::-1]
        ent_tie = {"n_windows": nW,
            "n_distinct_scores": int(len(uniq_scores)),
            "n_distinct_scores_in_nominal_top20": int(len(np.unique(np.round(top_sorted[:K], 12)))),
            "tier_size_at_k20": len(T_full),
            "n_tied_with_best": int((s_full >= s_full.max() - EPS).sum()),
            "n_within_1e-4_of_best": int((s_full >= s_full.max() - 1e-4).sum()),
            "n_within_1e-3_of_best": int((s_full >= s_full.max() - 1e-3).sum())}
        s_b = winsc(mf_b, w)
        taus = np.array([kendalltau(s_full, s_b[i]).statistic for i in range(B)])
        jacs = np.array([jac(T_full, tier(s_b[i])) for i in range(B)])
        tier_arr = np.array(sorted(T_full))
        memb = np.array([[int(i in tier(s_b[b_])) for i in tier_arr] for b_ in range(0, B, 5)])
        curve = []
        for ss in [10, 25, 50, 100, 250, 500, 1000, 2000, n]:
            if ss > n: continue
            tt, jj = [], []
            for _ in range(NSUB):
                sel = rng.choice(n, ss, replace=False)
                s2 = winsc(modal(O[sel].sum(axis=0, keepdims=True), L, ss), w)[0]
                tt.append(kendalltau(s_full, s2).statistic); jj.append(jac(T_full, tier(s2)))
            curve.append({"n": int(ss), "kendall_tau_b_mean": round(float(np.mean(tt)), 4),
                          "kendall_tau_b_sd": round(float(np.std(tt)), 4),
                          "tier_jaccard_mean": round(float(np.mean(jj)), 4),
                          "tier_jaccard_sd": round(float(np.std(jj)), 4)})
        gshift = []
        for g, cnt in sorted(((g, int((gt == g).sum())) for g in set(gt.tolist()) if g != "unassigned"),
                             key=lambda z: -z[1])[:5]:
            if cnt < 30: continue
            sel = np.where(gt == g)[0]
            s2 = winsc(modal(O[sel].sum(axis=0, keepdims=True), L, cnt), w)[0]
            gshift.append({"genotype": g, "n": cnt,
                           "kendall_tau_b_vs_pooled": round(float(kendalltau(s_full, s2).statistic), 4),
                           "tier_jaccard_vs_pooled": round(float(jac(T_full, tier(s2))), 4)})
        s_u = winsc(modal(onehot(uq).sum(axis=0, keepdims=True), L, uq.shape[0]), w)[0]
        po["window_%d" % w] = {**ent_tie,
            "bootstrap_B": B,
            "kendall_tau_b_bootstrap_mean": round(float(taus.mean()), 4),
            "kendall_tau_b_bootstrap_ci95": [round(float(np.percentile(taus, 2.5)), 4),
                                             round(float(np.percentile(taus, 97.5)), 4)],
            "tier_jaccard_bootstrap_mean": round(float(jacs.mean()), 4),
            "tier_jaccard_bootstrap_ci95": [round(float(np.percentile(jacs, 2.5)), 4),
                                            round(float(np.percentile(jacs, 97.5)), 4)],
            "per_window_tier_retention": {"min": round(float(memb.mean(axis=0).min()), 3),
                                          "median": round(float(np.median(memb.mean(axis=0))), 3),
                                          "max": round(float(memb.mean(axis=0).max()), 3)},
            "sample_size_curve": curve, "genotype_shift": gshift,
            "unique_vs_all_kendall_tau_b": round(float(kendalltau(s_full, s_u).statistic), 4),
            "unique_vs_all_tier_jaccard": round(float(jac(T_full, tier(s_u))), 4)}
        with open(os.path.join(RES, "windows_%s_w%d.csv" % (prot, w)), "w", newline="") as fh:
            wr = csv.writer(fh); wr.writerow(["start_pos","end_pos","mean_modal_freq","in_tier_k20"])
            for i in range(nW): wr.writerow([i+1, i+w, round(float(s_full[i]), 6), int(i in T_full)])
    OUT[prot] = po
json.dump(OUT, open(os.path.join(RES, "02_analysis.json"), "w"), indent=2)
for prot in ("H","F"):
    o=OUT[prot]; print("=== %s  n=%d unique=%d invariant=%d (%.2f%%)"%(prot,o["n"],o["n_unique"],o["invariant_positions"],o["invariant_pct"]))
    for w in (9,15):
        k=o["window_%d"%w]
        print("  w=%d  windows=%d distinct scores=%d  tier@k20=%d  tied with best=%d"%(
            w,k["n_windows"],k["n_distinct_scores"],k["tier_size_at_k20"],k["n_tied_with_best"]))
        print("        bootstrap tau-b %.4f [%.4f,%.4f] | tier Jaccard %.4f [%.4f,%.4f] | retention min %.3f"%(
            k["kendall_tau_b_bootstrap_mean"],*k["kendall_tau_b_bootstrap_ci95"],
            k["tier_jaccard_bootstrap_mean"],*k["tier_jaccard_bootstrap_ci95"],
            k["per_window_tier_retention"]["min"]))
        print("        genotype:", ", ".join("%s(n=%d) J=%.3f"%(g["genotype"],g["n"],g["tier_jaccard_vs_pooled"]) for g in k["genotype_shift"]))
        print("        n=100 J=%.3f | n=1000 J=%.3f | unique-vs-all J=%.3f"%(
            [c for c in k["sample_size_curve"] if c["n"]==100][0]["tier_jaccard_mean"],
            [c for c in k["sample_size_curve"] if c["n"]==1000][0]["tier_jaccard_mean"],
            k["unique_vs_all_tier_jaccard"]))
