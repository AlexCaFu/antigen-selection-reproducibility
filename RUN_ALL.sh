#!/usr/bin/env bash
# Single ordered execution of the whole analysis, from the deposited inputs.
#
# Every result file in results/ and every figure in figures/ is produced by this script.
# Retrieval steps that contact GenBank and IEDB are listed but not run by default, because a
# fresh retrieval returns a different record set and every downstream number would move; the
# retrieved inputs ship with the deposit and their checksums are in MANIFEST.sha256. Set
# RETRIEVE=1 to run them, and expect the reported values to change.
#
# Parameters are explicit rather than defaulted, so the run is described by this file alone.
# Time budgets are ceilings: a script that reaches its budget prints "budget reached" and writes
# partial output, so RUN_ALL verifies the record count of each output rather than the exit code.
set -euo pipefail
cd "$(dirname "$0")"
D=data/panel; R=results; M=results; LOG=run_today.log
: > "$LOG"
step () { echo "=== $* ===" | tee -a "$LOG"; }
run  () { step "$*"; local t0=$SECONDS; python3 "$@" >> "$LOG" 2>&1; echo "    elapsed $((SECONDS-t0))s" | tee -a "$LOG"; }

if [ "${RETRIEVE:-0}" = "1" ]; then
  run scripts/01_download.py data
  run scripts/09_multi_download.py data
  run scripts/10_download_panel.py "$D"
  run scripts/20_panel_expand.py "$D" "$R" "$M"
  run scripts/41_iedb_organism_discovery.py
  run scripts/61_iedb_retrieve_with_assay.py "$R"
fi

# Curation of the measles records. Produces data/seqs_H.txt and data/seqs_F.txt, which 20 of the
# analysis scripts read. These were absent from earlier deposits, so the measles antigens could
# not be located on a fresh run. AUDIT.md 53.
# Curated sequences go to results/, which is where the seven scripts that hard-code the path
# expect them and what the fourteen that take it as an argument are given. Two conventions
# coexisted in earlier deposits and the run died on the mismatch. AUDIT.md 54.
run scripts/02_curate.py data results

run scripts/21_full_panel_analysis.py "$D" "$R" "$M" 1800
run scripts/25_exact_panel_analysis.py "$D" "$R" "$M" 5400
run scripts/24_matched_subsample_variance.py "$D" "$R" "$M" 30 500 5400
run scripts/26_redundancy_sensitivity.py "$D" "$R" "$M" 500 3600
run scripts/27_audit_class_tests.py
run scripts/28_rbo_tieaware.py "$D" "$R" "$M" 500 3600
run scripts/29_rbo_selfbaseline.py
run scripts/31_sample_size_curves.py
run scripts/33_cluster_aware_inference.py
run scripts/34_power_analysis.py
run scripts/35_multiscore.py "$D" "$R" "$M" 400 7200
run scripts/36_between_score_agreement.py
run scripts/37_multiscore_inference.py
run scripts/38_multiscore_audit.py
run scripts/40_score_monotonicity.py
# 43, 44 and 54 are the superseded consensus-only epitope analysis, replaced by 62. They do not
# run against the deposit as shipped and the manuscript reports none of their values, so they are
# retained for provenance and excluded from the run. AUDIT.md 56.
run scripts/45_epitope_audit.py
run scripts/47_operating_threshold.py
run scripts/48_threshold_audit.py
run scripts/49_crosslang_bootstrap_test.py
run scripts/50_bootstrap_mcse.py
run scripts/55_seed_resume_check.py
run scripts/56_rank_metric_demonstration.py
run scripts/57_background_sensitivity.py
run scripts/58_persistence_sensitivity.py
run scripts/59_new_analyses_audit.py
NSEQ_MAP=100000 run scripts/62_epitope_mapping_audit.py
run scripts/66_epitope_paired_comparison.py
run scripts/64_chance_match.py
run scripts/65_measles_summary.py
# Needs rbo_self_baseline.json from step 29 and must precede Figure 4, which reads its output.
run scripts/67_score_grid_saturation.py
run scripts/52_deposit_untraced.py

# Figures last, so every panel is drawn from the results this run produced.
run scripts/23_figures.py "$R" figures
run scripts/30_figures_exact.py
run scripts/32_figure4_samplesize.py
run scripts/39_figures_multiscore.py
run scripts/63_figure6_mapping_audit.py

run scripts/60_deposit_path_scan.py
step "run complete"
