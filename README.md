# antigen-selection-reproducibility

When does conservation-based selection of candidate vaccine antigens produce a
reproducible shortlist?

This repository holds the sequence provenance, analysis code, result files and
pre-submission audit record behind an analysis of 31 viral vaccine antigens
from 14 virus families. The measles subset, which was analysed first and in
greater depth, is retained in full.

## Headline results

Every quantity below is deterministic, is verified exactly against an
independent base R reimplementation (see `AUDIT.md`), and does not depend on
resampling. The resampling-dependent quantities are reported in the manuscript
with their intervals and are not restated here.

- The panel is 31 viral antigens across 14 virus families, 95,155 sequences in
  total, with the inclusion ledger for all 39 retrieved targets in
  `results/untraced_numbers.json`.
- Score resolution differs by an order of magnitude between scores. The median
  fraction of windows carrying a distinct score at width 9 is 0.361 under the
  modal residue frequency and 0.987 under relative entropy.
- Scores disagree with each other on identical data. Across the 310 pairwise
  comparisons at width 9 the median top-weighted agreement is 0.166, and 47 of
  the 310 comparisons select score-equivalence tiers that share no window.
- Agreement between two tie-breaks of one score vector is exactly 1 under
  Kendall tau-b and under the tier Jaccard index, and below 1 under
  rank-position metrics, which is why rank-position metrics are not used.

The study concerns selection procedures and methodology. It identifies no
vaccine candidate and makes no claim that any peptide is immunogenic,
protective or safe.

## Layout

```
data/            measles H and F downloads with provenance and checksums
data/panel/      the 31-antigen panel, gzipped, with provenance
scripts/         Python reference implementation, numbered in execution order
R/               independent base-R reimplementation for verification
results/         measles result files
results/panel/   panel result files, including the mechanism test
figures/         measles figures
figures/panel/   Figure 1 and Figure 2 of the manuscript
AUDIT.md         pre-submission adversarial audit and defect register
MANIFEST.sha256  checksum of every file, regenerated last
```

## Inclusion rule for the panel

Modal full length of at least 200 residues and at least 100 sequences at that
length. Eight of 39 candidate antigens were excluded under this rule, in every
case because retrieved records were dominated by fragments or too few
full-length sequences existed.

## The measles subset

## Data

Sequences were retrieved from NCBI Protein on 18 November 2026 using the
queries recorded verbatim in `data/provenance.json`, together with the SHA256
checksum of each downloaded file.

| Protein | Query length filter | Retrieved | Analysed | Unique | Countries | Genotype assigned |
|---|---|---|---|---|---|---|
| H | 617 aa | 4,290 | 4,185 | 1,023 | 188 | 3,632 (86.8%) |
| F | 550 aa | 3,180 | 3,066 | 287 | 135 | 3,031 (98.9%) |

Sequences containing any non-standard residue were excluded (105 for H, 114
for F). Because every retained sequence is exactly the canonical length, the
analysis is performed on ungapped position-wise comparison rather than on a
multiple sequence alignment. This is a deliberate simplification and is
declared in the manuscript.

Genotype was parsed from the GenPept `/isolate`, `/strain`, `/note` and
DEFINITION fields, accepting both the bracket form and the explicit
`genotype: X` form, and validated against the WHO measles genotype list.
Genotype could not be assigned for 553 H and 35 F records; these are retained
in the pooled analysis and excluded from the genotype-stratified analysis.
The dominant assignments are D8 (2,234 H; 2,225 F), B3 (617; 439), H1 (398;
223) and D4 (286; 119).

## Layout

```
data/        raw NCBI downloads (gzipped) and provenance.json with checksums
scripts/     Python reference implementation, numbered in execution order
R/           independent R reimplementation for verification
results/     every result file; all manuscript numbers come from here
figures/     Figure 1 and the graphical abstract, in PNG and PDF
MANIFEST.sha256   checksum of every file, regenerated last
```

## Reproducing the analysis

### Python reference implementation

```
python3 scripts/01_download.py data          # re-retrieves from NCBI; counts will differ as the database grows
python3 scripts/02_curate.py  data results
python3 scripts/03_analysis.py results
python3 scripts/04_figures.py results figures
python3 scripts/05_graphical_abstract.py results figures
```

Steps 2 to 5 are the superseded measles-only pipeline and reproduce none of the
manuscript's tables or figures; see the section on superseded files below. Step 1 re-queries NCBI, so it will return more sequences than the
deposited snapshot; use the deposited `data/` to reproduce the manuscript.

Requires Python 3.11 or later with numpy, scipy and matplotlib. No internet
access is needed for steps 2 to 5.

### R verification

Open `R/reproduce_all.R`, set `DEPOSIT` to the path of this folder, and paste
the file into the R console. It requires base R only.

Deterministic quantities reproduce exactly: per-position entropy, modal
residue frequency, window scores, the full-data ranking, the tie counts, the
genotype-stratified comparisons and the unique-sequence comparison.

Bootstrap and subsampling quantities reproduce within Monte Carlo error only,
because R and NumPy use different random number generators. The manuscript
states this. Both implementations use 1,000 bootstrap resamples and 100
repeats per subsample size.

## Superseded files and the legacy pipeline

Scripts `01_download.py` through `05_graphical_abstract.py`, and the result
files `results/02_analysis.json` and `results/03_ties.json`, are the original
measles-only pipeline. They are retained for provenance and are superseded.
Do not use them to reproduce the manuscript, for two reasons.

First, they cover two antigens, not the panel of 31, and produce none of the
manuscript's tables or figures.

Second, `03_analysis.py` computes the sliding-window score by cumulative-sum
differencing on a float32 array, which splits exact ties and inflates the count
of distinct window scores. The modal-frequency score is a rational with
denominator n times w and the count is exactly computable in integers. The
exact values are 368 distinct scores for haemagglutinin 9-mers and 146 for
fusion protein 9-mers, against 440 and 149 in `results/02_analysis.json`, an
overstatement of 19.6 per cent for haemagglutinin. The error runs in the
direction that makes the scores look less degenerate than they are. The current
pipeline accumulates in int64 and is exact; `results/multiscore.json` records a
distinct score fraction of 0.604269 for haemagglutinin 9-mers, which is 368 of
609. No value from the legacy pipeline enters the manuscript.

The following result files are also superseded and are retained only for
provenance: `results/verified_reference_accessions.json`, from the withdrawn
first epitope mapping, and the figure files `figures/Figure1.pdf`,
`figures/Figure2_forest.*` and `figures/Figure2_rbo_forest.*`. The figures
corresponding to the manuscript legends are `Figure1_decomposition`,
`Figure2_score_comparison`, `Figure3_variance_sources`, `Figure4_sample_size`,
`Figure5_measles_scores` and `Figure6_epitope_recovery`.

## Adversarial audit

`AUDIT.md` records a pre-submission audit of this code that found three real
defects, all fixed here, together with the classes checked and found clean and
the residual uncertainty. It is part of the deposit by design.

## Depositing a release

See `DEPOSIT_STEPS.md`.

## Licence

MIT, see `LICENSE`. Sequence records are from NCBI and remain subject to the
terms of the originating submitters.

## Which file a number comes from

The deterministic columns of Table 3 and every panel-wide quantity trace to
`results/multiscore.json`, which holds the 400 resample run. The bootstrap
column of Table 3 and the corresponding values in Figure 5 are means over 3,000
resamples and trace to `results/bootstrap_mcse.json`. The two differ by up to
0.010 for the modal frequency and Shannon entropy, which is the Monte Carlo
error of a 400 resample draw and is recorded in AUDIT.md under defect 10.

## Verifying in R

`bash run_verification.sh` runs five blocks: the checksum manifest, 566
deterministic comparisons of the modal frequency pipeline, a bootstrap
comparison within Monte Carlo error, the December 2026 analyses, and 2,232
deterministic comparisons of the five-score analysis including the tie-breaking
baseline and rank-biased overlap. Set `MS_B=400` to add the stochastic
five-score comparison, which takes about five minutes. No R packages are needed.

## Two directories that are archival, not current

`scripts_panel_v3/` is a snapshot of the superseded three-antigen panel stage, retained for
provenance. It reads a `results_exact/` layout that this deposit no longer ships in full, so it
does not run as deposited; `scripts/60_deposit_path_scan.py` reports its 20 unresolvable
references rather than excluding them, so the count stays honest. Every script under `scripts/`,
`R/` and `manuscript/` resolves against the deposit as shipped.

`results_exact/` retains one file, `panel_background.json`, from that same stage. It is not the
background behind any value reported in the manuscript. The reported relative entropy and
Jensen-Shannon divergence are computed against `results/panel_background.json`, which aggregates
50,973,967 residues over the 31 included antigens; the superseded file aggregates 8,536,890. Both
carried the same descriptive note until this was found, and the superseded file's note now says so.
