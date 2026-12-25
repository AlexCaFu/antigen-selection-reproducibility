"""Chance-match exposure of the two epitope mapping rules.

An eight-residue peptide is the shortest this analysis accepts, so it is the worst case for a
spurious match. Under consensus mapping the peptide is searched against one per-position modal
consensus of a few hundred residues. Under observed-sequence mapping it is accepted if it occurs
anywhere in any observed sequence, so the number of sites searched grows with the depth of the
sequence set and the chance-match probability grows with it. This script quantifies both against
the panel's own residue composition rather than a uniform alphabet, because the composition is
skewed and a uniform calculation understates the probability by about a factor of four.

Writes results/chance_match_by_mapping.json. AUDIT.md 50.
"""
import gzip, glob, json, os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "results")
K = 8

bg = json.load(open(os.path.join(R, "panel_background.json")))
f = np.array(bg["frequencies"], dtype=float)
f = f / f.sum()
pid = float(np.sum(f ** 2))          # probability two independent draws agree
p_site = pid ** K                    # an eight-mer matching one given site

ms = json.load(open(os.path.join(R, "multiscore.json")))
included = {k for k, v in ms.items() if not v.get("excluded")}

rows = []
for path in sorted(glob.glob(os.path.join(ROOT, "data", "panel", "*.fasta.gz"))):
    ag = os.path.basename(path).replace(".fasta.gz", "")
    if ag not in included:
        continue
    n = tot = L = cur = 0
    for line in gzip.open(path, "rt"):
        if line.startswith(">"):
            if cur:
                tot += cur; n += 1; L = max(L, cur)
            cur = 0
        else:
            cur += len(line.strip())
    if cur:
        tot += cur; n += 1; L = max(L, cur)
    rows.append({"antigen": ag, "n_sequences": n, "modal_length": L,
                 "p_consensus": max(L - K + 1, 0) * p_site,
                 "p_observed": max(tot - (K - 1) * n, 0) * p_site})

if not rows:
    raise SystemExit("no included antigen sequence files found under data/panel")

pc = [r["p_consensus"] for r in rows]
po = [r["p_observed"] for r in rows]
out = {"per_site_identity": round(pid, 6), "p_8mer_one_site": p_site, "k": K,
       "n_antigens": len(rows),
       "consensus_range": [min(pc), max(pc)],
       "observed_range": [min(po), max(po)],
       "worst_observed": max(rows, key=lambda r: r["p_observed"])["antigen"],
       "decay_per_extra_residue": round(pid, 6),
       "note": ("Chance matches are one-sided: they add coverage and so push the observed-sequence "
                "mapping toward saturation. The probability falls by a factor of the per-site "
                "identity for each residue beyond eight."),
       "rows": rows}
json.dump(out, open(os.path.join(R, "chance_match_by_mapping.json"), "w"), indent=1)
print("antigens: %d" % len(rows))
print("consensus mapping: %.2e to %.2e" % (min(pc), max(pc)))
print("observed mapping : %.2e to %.2e  (worst: %s)" % (min(po), max(po), out["worst_observed"]))
