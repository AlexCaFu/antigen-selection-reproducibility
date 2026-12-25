"""Chance-match exposure of the two epitope mapping rules.

An eight-residue peptide is the shortest this analysis accepts, so it is the worst case for a
spurious match. Under consensus mapping the peptide is searched against one per-position modal
consensus of a few hundred residues. Under observed-sequence mapping it is accepted if it occurs
anywhere in any observed sequence, so the number of sites searched grows with the depth of the
sequence set and the chance-match probability grows with it. This script quantifies both against
the panel's own residue composition rather than a uniform alphabet, because the composition is
skewed and a uniform calculation understates the probability by about a factor of four.

The depth searched is the curated set, not the retrieved file. Curation keeps a sequence only
if its length equals the reference length and it contains none but the twenty standard residues,
as in 35_multiscore.py, and the earlier version of this script counted retrieved records instead.
Two antigens sat at the retrieval cap of 20,000 and the discrepancy reached 1,541 sequences.

Writes results/chance_match_by_mapping.json. AUDIT.md 50, repaired under 64.
"""
import gzip, glob, json, os, re
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "results")
K = 8
NON_STANDARD = r"[^ACDEFGHIKLMNPQRSTVWY]"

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
    seqs = []; cur = []
    for line in gzip.open(path, "rt"):
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            cur = []
        elif line.strip():
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    if not seqs:
        continue
    # The curation rule of 35_multiscore.py, which defines the set the mapping actually searches.
    L = len(seqs[0])
    seqs = [s for s in seqs if len(s) == L and not re.search(NON_STANDARD, s)]
    n = len(seqs); tot = n * L
    if n != ms[ag].get("n_sequences", n):
        raise SystemExit("curated count for %s disagrees with multiscore.json: %d against %d"
                         % (ag, n, ms[ag].get("n_sequences")))
    rows.append({"antigen": ag, "n_curated_sequences": n, "reference_length": L,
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
