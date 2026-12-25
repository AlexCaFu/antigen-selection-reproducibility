"""Measles-specific summary: the values reported in the measles Results section.

Every number in that section derives from results/multiscore.json and
results/between_score_agreement.json, but the derived quantities (per-antigen medians over
score pairs, the rank of an antigen within the panel, the count of score pairs whose tiers are
disjoint) are not themselves stored. This script computes them and deposits them, so the section
traces to a result file rather than to an interactive calculation. AUDIT.md 51.
"""
import json, os, statistics as st

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "results")
SCORES = ["modal", "shannon", "relent", "jsd", "blosum"]
TARGETS = ["Measles_H", "Measles_F"]

ms = json.load(open(os.path.join(R, "multiscore.json")))
bsa = json.load(open(os.path.join(R, "between_score_agreement.json")))
included = [k for k, v in ms.items() if not v.get("excluded")]

out = {"n_included": len(included), "antigens": {}, "panel": {}}

for w in ("window_9", "window_15"):
    meds = []
    for ag in included:
        rec = bsa.get(ag, {}).get(w)
        if rec:
            meds.append((st.median([v["rbo"] for v in rec.values()]), ag))
    meds.sort()
    out["panel"][w] = {"median_of_per_antigen_medians": round(st.median([m for m, _ in meds]), 4),
                       "n_antigens": len(meds)}
    for ag in TARGETS:
        rec = bsa.get(ag, {}).get(w)
        if not rec:
            continue
        rbo = {k: v["rbo"] for k, v in rec.items()}
        tj = {k: v["tier_jaccard"] for k, v in rec.items()}
        lo = min(rbo, key=rbo.get)
        hi = max(rbo, key=rbo.get)
        med = st.median(rbo.values())
        entry = out["antigens"].setdefault(ag, {})
        entry[w] = {
            "n_score_pairs": len(rbo),
            "median_between_score_rbo": round(med, 4),
            "lowest_pair": lo, "lowest_rbo": round(rbo[lo], 4),
            "highest_pair": hi, "highest_rbo": round(rbo[hi], 4),
            "pairs_with_disjoint_tiers": sum(1 for v in tj.values() if v == 0.0),
            "rank_ascending_in_panel": [a for _, a in meds].index(ag) + 1,
        }

for ag in TARGETS:
    rec = ms.get(ag)
    if not rec:
        continue
    entry = out["antigens"].setdefault(ag, {})
    entry["n_records"] = rec.get("n_sequences") or rec.get("n")
    entry["modal_length"] = rec.get("modal_length") or rec.get("L")
    for w in ("window_9", "window_15"):
        per = {}
        for sc in SCORES:
            d = rec["scores"][sc][w]
            per[sc] = {"distinct_score_fraction": d["distinct_score_fraction"],
                       "tier_size": d["tier_size"],
                       "rbo_self_baseline": d["rbo_self_baseline"],
                       "rbo_bootstrap_mean": d["rbo_bootstrap_mean"]}
        entry.setdefault(w, {})["per_score"] = per

json.dump(out, open(os.path.join(R, "measles_summary.json"), "w"), indent=1)
for ag in TARGETS:
    e = out["antigens"][ag]["window_9"]
    print("%s w9: median between-score RBO %.3f, %d of %d pairs with disjoint tiers, rank %d of %d"
          % (ag, e["median_between_score_rbo"], e["pairs_with_disjoint_tiers"],
             e["n_score_pairs"], e["rank_ascending_in_panel"], out["panel"]["window_9"]["n_antigens"]))
print("panel median of per-antigen medians at w9: %.3f" % out["panel"]["window_9"]["median_of_per_antigen_medians"])
