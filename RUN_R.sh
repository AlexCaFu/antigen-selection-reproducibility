#!/usr/bin/env bash
# Independent verification of the analysis in base R, with no package dependencies.
#
# Run this after RUN_ALL.sh, from the repository root, on a machine other than the one that
# produced the results if possible: the point of the check is that a second implementation on a
# second platform agrees, so a different operating system, R build and BLAS make it stronger.
#
#   bash RUN_R.sh            deterministic checks only, a few minutes
#   BOOT=400 bash RUN_R.sh   adds the bootstrap cross-checks, roughly half an hour
#
# Every log is written into results/ with the date in its name, so a later run does not overwrite
# an earlier one. R 4.3.3 was used for the deposited logs; any R 4.x should serve.
set -euo pipefail
cd "$(dirname "$0")"
D=data/panel; R=results; DATE=$(date +%Y-%m-%d)
command -v Rscript >/dev/null || { echo "Rscript not found on PATH"; exit 1; }
Rscript -e 'cat(R.version.string, "\n")'

# The five-score analysis: BLOSUM62 entries, the 1e-12 canonicalisation, the score-equivalence
# tier, and expected rank-biased overlap under uniform tie-breaking.
echo "== verify_multiscore.R =="
Rscript R/verify_multiscore.R . 0 | tee "$R/r_multiscore_deterministic_$DATE.txt"

# The single-score pipeline under the integer reformulation. The third argument must be
# panel_exact.json: full_panel.json omits score_denominator and n_distinct_scores.
echo "== verify_panel.R =="
Rscript R/verify_panel.R "$D" "$R" "$R/panel_exact.json" "$R/r_verification_exact_$DATE.tsv" \
  | tee "$R/r_verification_panel_$DATE.log"

# The December additions: rank-metric behaviour under ties, background sensitivity, persistence.
echo "== verify_new_analyses.R =="
Rscript R/verify_new_analyses.R . | tee "$R/r_new_analyses_$DATE.log"

if [ "${BOOT:-0}" != "0" ]; then
  echo "== crosscheck_bootstrap.R, B=$BOOT =="
  Rscript R/crosscheck_bootstrap.R "$D" "$R" "$R/panel_exact.json" "$BOOT" \
    Measles_H,Measles_F,VZV_gE,SARSCoV2_N | tee "$R/r_bootstrap_crosscheck_$DATE.txt"
  echo "== verify_multiscore.R with bootstrap, B=$BOOT =="
  Rscript R/verify_multiscore.R . "$BOOT" all | tee "$R/r_multiscore_bootstrap_${BOOT}_$DATE.txt"
fi
echo "R verification complete"
