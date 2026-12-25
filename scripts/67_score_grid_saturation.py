"""Score-grid saturation: how much of the attainable score grid each antigen actually occupies.

Why. Figure 4 asks whether the ties that dominate this analysis are forced by the coarseness of
the score grid or are a property of the sequences. At a given sample size the modal-frequency score
can take only finitely many values, and if that number were smaller than the number of windows then
ties would be arithmetically unavoidable and the finding would be an artifact of the measure. It is
not: for all 31 antigens the attainable grid is larger than the window count, by 2.1 to 294.4 fold,
and the observed occupancy is far below either. Ties come from the sequences.

Definitions, all on the exact integer formulation.

  n                  curated sequences, after the rule in 35_multiscore.py
  n_windows          L - w + 1 at w = 9, the windows the selection ranks
  observed_distinct  distinct values of the integer window score actually taken
  grid_values        distinct values the integer window score could take. Each position's modal
                     count lies in [ceil(n/20), n]: at most n by definition, and at least ceil(n/20)
                     because twenty residues cannot cover n sequences without one occurring that
                     often. A window score is the sum of w such counts, so the attainable sums run
                     over [w*ceil(n/20), w*n], which is w*(n - ceil(n/20)) + 1 values.
  attainable         min(grid_values, n_windows). Distinct observed values cannot exceed either the
                     grid or the number of windows, and the binding constraint is reported.
  saturation         observed_distinct / attainable, the occupancy Figure 4 plots
  baseline_rbo       the within-score tie-breaking baseline at w = 9, read from
                     results/rbo_self_baseline.json, which 29_rbo_selfbaseline.py produces

This script was written after the fact. The file it writes was carried forward from an earlier
session with no deposited generator, which AUDIT.md recorded as open from round 17. Every field is
recomputed here from the sequences and from deposited result files, and the script fails rather
than writes if any field disagrees with the carried-forward values or with the distinct-score
fraction that 29_rbo_selfbaseline.py reports independently.

Writes results/score_grid_saturation.json. AUDIT.md 67.
"""
import gzip, json, math, os, re, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "results")
W = 9
AA = "ACDEFGHIKLMNPQRSTVWY"
IDX = {a: i for i, a in enumerate(AA)}
NON_STANDARD = r"[^ACDEFGHIKLMNPQRSTVWY]"


def read_fasta(path):
    out, started, buf = [], False, []
    with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if started:
                    out.append("".join(buf))
                started, buf = True, []
            elif line.strip():
                buf.append(line.strip())
    if started:
        out.append("".join(buf))
    return out


def read_tsv(path):
    # Accession, genotype, sequence. Measuring these files by raw line length overstates the
    # sequence by the width of the first two columns and their tabs. See AUDIT.md round 19.
    out = []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[-1].strip():
                out.append(parts[-1].strip())
    return out


def curate(seqs):
    # The rule of 35_multiscore.py, which defines the set every reported number is computed on.
    L = len(seqs[0])
    return [s for s in seqs if len(s) == L and not re.search(NON_STANDARD, s)], L


targets = [(os.path.basename(f).replace(".fasta.gz", ""),
            os.path.join(ROOT, "data", "panel", f), "fasta")
           for f in sorted(os.listdir(os.path.join(ROOT, "data", "panel")))
           if f.endswith(".fasta.gz")]
targets += [("Measles_H", os.path.join(R, "seqs_H.txt"), "tsv"),
            ("Measles_F", os.path.join(R, "seqs_F.txt"), "tsv")]

baseline = json.load(open(os.path.join(R, "rbo_self_baseline.json")))
previous = {}
prev_path = os.path.join(R, "score_grid_saturation.json")
if os.path.exists(prev_path):
    previous = json.load(open(prev_path))

out = {}
for name, path, kind in targets:
    if name not in baseline:
        continue
    seqs, L = curate(read_fasta(path) if kind == "fasta" else read_tsv(path))
    n = len(seqs)
    if n == 0:
        continue
    X = np.array([[IDX[c] for c in s] for s in seqs], dtype=np.uint8)
    counts = np.zeros((L, 20), dtype=np.int64)
    for j in range(20):
        counts[:, j] = (X == j).sum(axis=0)
    modal = counts.max(axis=1)                                    # integer, no division
    sums = np.convolve(modal, np.ones(W, dtype=np.int64), "valid")  # integer window scores

    n_windows = L - W + 1
    observed = len(set(sums.tolist()))
    grid = W * (n - math.ceil(n / 20)) + 1
    attainable = min(grid, n_windows)
    out[name] = {"n": n,
                 "n_windows": n_windows,
                 "observed_distinct": observed,
                 "attainable": attainable,
                 "grid_values": grid,
                 "saturation": round(observed / attainable, 4),
                 "baseline_rbo": baseline[name]["window_%d" % W]["rbo_self_p95"]}

if len(out) != 31:
    sys.exit("expected 31 antigens, assembled %d" % len(out))

# The claim Figure 4 annotates. If this ever fails the panel's argument fails with it.
forced = [k for k, v in out.items() if v["grid_values"] <= v["n_windows"]]
if forced:
    sys.exit("grid no longer exceeds the window count for: %s" % ", ".join(forced))

# Independent cross-check: 29_rbo_selfbaseline.py reports the same occupancy as a fraction.
for k, v in out.items():
    reported = baseline[k]["window_%d" % W].get("distinct_score_fraction")
    if reported is None:
        continue
    if abs(v["observed_distinct"] / v["n_windows"] - reported) > 5e-6:
        sys.exit("occupancy for %s disagrees with rbo_self_baseline.json: %.6f against %.6f"
                 % (k, v["observed_distinct"] / v["n_windows"], reported))

# Regression against the carried-forward file, which this script exists to replace.
if previous:
    diffs = []
    for k in sorted(set(previous) | set(out)):
        a, b = previous.get(k), out.get(k)
        if a is None or b is None:
            diffs.append("%s present in only one" % k); continue
        for f in sorted(set(a) | set(b)):
            if a.get(f) != b.get(f):
                diffs.append("%s.%s: carried %r, recomputed %r" % (k, f, a.get(f), b.get(f)))
    print("regression against the carried-forward file: %d fields compared, %d differ"
          % (sum(len(v) for v in previous.values()), len(diffs)))
    for d in diffs[:20]:
        print("  " + d)
    if diffs:
        sys.exit("the recomputation does not reproduce the carried-forward file")

json.dump(out, open(prev_path, "w"), indent=2)
sats = [v["saturation"] for v in out.values()]
ratio = [v["grid_values"] / v["n_windows"] for v in out.values()]
print("antigens: %d" % len(out))
print("saturation: %.4f to %.4f, median %.4f" % (min(sats), max(sats), float(np.median(sats))))
print("grid over window count: %.1f to %.1f fold" % (min(ratio), max(ratio)))
