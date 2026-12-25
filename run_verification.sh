#!/bin/bash
# Independent verification of the deposited results, in base R.
# Usage:  bash run_verification.sh
# Run it from the top folder of this deposit. No R packages are needed.
set -u
cd "$(dirname "$0")"

if ! command -v Rscript >/dev/null 2>&1; then
  echo "Rscript was not found on this machine."
  echo "Install R first, then run this script again. See HOW_TO_RUN_R.md."
  exit 1
fi

echo "============================================================"
echo " Independent verification, antigen-selection-reproducibility"
echo " started $(date)"
Rscript -e 'cat(" ", R.version.string, "\n")'
echo "============================================================"
fail=0

echo
echo "[1/5] Checksums of every deposited file"
if command -v shasum >/dev/null 2>&1; then
  if shasum -a 256 -c MANIFEST.sha256 --quiet 2>/dev/null; then
    echo "      MANIFEST verified: every file matches its recorded checksum."
  else
    echo "      MANIFEST MISMATCH. Some file differs from the deposited checksum."; fail=1
  fi
else
  echo "      shasum not found, skipped."
fi

echo
echo "[2/5] Deterministic quantities, Python against base R, 566 comparisons"
if Rscript R/verify_panel.R data/panel results results/panel_exact.json results/r_verification_local.tsv; then
  echo "      done, output written to results/r_verification_local.tsv"
else
  echo "      FAILED"; fail=1
fi

echo
echo "[3/5] Bootstrap quantities, compared within Monte Carlo error"
echo "      resamples: ${BOOT_B:=300}   antigens: ${BOOT_AG:=Measles_H,Measles_F,VZV_gE,CHIKV_E1}"
echo "      raise with:  BOOT_B=4000 BOOT_AG=all bash run_verification.sh"
BOOT_ARG="$BOOT_AG"; [ "$BOOT_ARG" = "all" ] && BOOT_ARG=""
if Rscript R/crosscheck_bootstrap.R data/panel results results/panel_exact.json "$BOOT_B" $BOOT_ARG \
     > results/r_bootstrap_local.txt 2>&1; then
  tail -n 12 results/r_bootstrap_local.txt
  echo "      done, output written to results/r_bootstrap_local.txt"
else
  echo "      FAILED, see results/r_bootstrap_local.txt"; fail=1
fi

echo
echo "[4/5] The analyses added in December 2026"
if Rscript R/verify_new_analyses.R .; then :; else echo "      FAILED"; fail=1; fi

echo
echo "[5/5] The five-score analysis, including rank-biased overlap"
echo "      resamples: ${MS_B:=0}   antigens: ${MS_AG:=Measles_H,Measles_F}"
echo "      MS_B=0 checks the deterministic fields only, which is the exact comparison."
echo "      raise with:  MS_B=400 bash run_verification.sh"
if Rscript R/verify_multiscore.R . "$MS_B" "$MS_AG"; then :; else echo "      FAILED"; fail=1; fi

echo
echo "============================================================"
if [ "$fail" -eq 0 ]; then
  echo " ALL CHECKS PASSED"
else
  echo " ONE OR MORE CHECKS FAILED, see the output above"
fi
echo " finished $(date)"
echo "============================================================"
exit $fail
