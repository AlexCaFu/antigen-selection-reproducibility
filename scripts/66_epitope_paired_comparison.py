"""Paired comparison of the two epitope mapping rules, on the antigens both can test.

The unpaired contrast between consensus mapping and observed-sequence mapping compares 13 antigens
against 6, and the seven that drop out are the seven highest-scoring, so most of the apparent fall
is composition rather than mapping. This script restricts to the antigens both rules can test and
reports the paired change, which is what the Results section states. AUDIT.md 41, 60.
"""
import json, os, statistics as st

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "results")
SCORES = ["modal", "shannon", "relent", "jsd", "blosum"]

d = json.load(open(os.path.join(R, "epitope_mapping_audit.json")))

def testable(variant):
    out = {}
    for ag, rec in d.items():
        if not isinstance(rec, dict):
            continue
        v = rec.get("variants", {}).get(variant) if "variants" in rec else rec.get(variant)
        if isinstance(v, dict) and v.get("scores"):
            out[ag] = v["scores"]
    return out

ca, oa = testable("consensus_all"), testable("observed_all")
common = sorted(set(ca) & set(oa))
dropped = sorted(set(ca) - set(oa), key=lambda a: -ca[a]["modal"])
if not common:
    raise SystemExit("no antigen is testable under both rules")

paired = {}
for sc in SCORES:
    c = [ca[a][sc] for a in common]
    o = [oa[a][sc] for a in common]
    paired[sc] = {"consensus_median_common": round(st.median(c), 4),
                  "observed_median_common": round(st.median(o), 4),
                  "median_paired_change": round(st.median([o[i] - c[i] for i in range(len(c))]), 4),
                  "consensus_median_all_testable": round(st.median([ca[a][sc] for a in ca]), 4)}

out = {"n_consensus_testable": len(ca), "n_observed_testable": len(oa),
       "n_common": len(common), "common": common,
       "dropped_under_observed_mapping": [{"antigen": a, "consensus_modal_z": round(ca[a]["modal"], 4)}
                                          for a in dropped],
       "paired": paired,
       "note": ("The dropped antigens are the highest-scoring under consensus mapping, so the "
                "unpaired contrast is largely composition. Compare consensus_median_common with "
                "consensus_median_all_testable to see the size of that effect.")}
json.dump(out, open(os.path.join(R, "epitope_paired_comparison.json"), "w"), indent=1)

print("consensus-testable %d, observed-testable %d, common %d" % (len(ca), len(oa), len(common)))
print("%-9s %9s %9s %9s %12s" % ("score", "cons(com)", "obs(com)", "change", "cons(all)"))
for sc in SCORES:
    p = paired[sc]
    print("%-9s %9.2f %9.2f %+9.2f %12.2f" % (sc, p["consensus_median_common"],
          p["observed_median_common"], p["median_paired_change"], p["consensus_median_all_testable"]))
print("dropped, highest first: " + ", ".join("%s %.2f" % (x["antigen"], x["consensus_modal_z"])
                                             for x in out["dropped_under_observed_mapping"][:3]) + " ...")
