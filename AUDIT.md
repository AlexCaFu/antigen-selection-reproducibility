# Adversarial audit of the analysis code

Run 18 November 2026 against the v1 pipeline, before any submission. Four
defects were found. Three were real and affected reported values. All are
fixed in the code in this repository, and every affected number has been
recomputed. This file is the record.

Defects found before publication are a success of the process. They are listed
here in full rather than silently corrected.

## Defect 1. Epitope evidence density was double counted

Severity: affects reported values.

An IEDB epitope record that maps to more than one reference accession for the
same protein was counted once per accession rather than once per record. The
measured inflation was 1.310x for H and 1.933x for F, applied non-uniformly
across positions.

Test that exposed it: count distinct `structure_id` values contributing to the
density array and compare with the number of increments applied.

Fix: each record contributes at most one unit per position, and the position
span is taken from the first matching reference accession in a fixed
precedence order. See `scripts/07_epitope_validation.py` v2.

Effect on conclusions: the direction is unchanged. Conserved tiers still carry
slightly lower epitope evidence density than background. The effect sizes are
smaller than the v1 values. For F 9-mers the ratio moved from 0.78 to 0.861.

## Defect 2. Rank-based metrics were contaminated by ties

Severity: affects reported values and, for F, affects interpretation.

Conservation scores are heavily tied. For F 9-mers all twenty windows in the
nominal top-20 share a single score value, and twenty-five windows are tied at
that value. Selecting twenty of twenty-five equally scoring windows is an
arbitrary act, so top-k overlap and rank-volatility metrics computed on that
selection were partly artifacts of the tie-breaking rule. Kendall tau was also
computed on artificially tie-broken ranks rather than on the scores.

Test that exposed it: count distinct score values within the nominal top-20
and count windows tied with the k-th best.

Fix: tie structure is now reported explicitly for every protein and window
width. Kendall tau-b is computed on scores. Top-k overlap is replaced by the
Jaccard index of score-equivalence tiers, defined as every window scoring at
least as well as the k-th best, which is invariant to tie-breaking. See
`scripts/03_analysis.py` v2.

Effect on conclusions: the instability finding survives and is cleaner. Under
the tie-aware metric the mean tier Jaccard under resampling is 0.669 for H
9-mers and 0.469 for F 15-mers, so roughly a third to a half of the candidate
tier is not retained across equally valid resamples of the same data.

## Defect 3. The genotype parser had low recall

Severity: affects reported values and statistical power.

Genotype was parsed only from the `/strain`, DEFINITION and `/note` fields,
using a bracket pattern. It ignored the `/isolate` qualifier, which carries the
genotype for a large share of recent submissions, the explicit
`/note="genotype: D8"` form, and the `[Measles virus genotype D8]` form in
DEFINITION. Qualifier continuation lines were not joined, so multi-line values
were truncated. Measured recall against genotype labels present anywhere in the
record was 0.686 for H and 0.564 for F.

Test that exposed it: compare the parser's assignments with records containing
a valid genotype token anywhere, then inspect the missed records by hand.

Fix: continuation lines are joined before qualifiers are read; `/isolate`,
`/strain`, `/note` and DEFINITION are all searched; both the bracket and the
explicit-note forms are accepted; all candidates are validated against the WHO
genotype list. See `scripts/02_curate.py` v2.

Effect on conclusions: genotype assignment rose from 1,839 to 3,632 for H
(43.9% to 86.8%) and from 1,292 to 3,031 for F (42.1% to 98.9%). D8 for H rose
from 767 to 2,234 sequences. The genotype-transfer finding is unchanged in
direction and is now supported by substantially greater power.

## Defect 4. Audit script read a quoted CSV with a naive split

Severity: none. Defect in the audit script, not in the pipeline or the
deposited data.

An interim audit script split curated CSV lines on commas rather than using a
CSV reader, so rows with a comma inside a quoted country or strain field
shifted columns. The deposited files are correctly quoted. Fixed by using
`csv.DictReader`.

## Classes checked and found clean

Off-by-one in window construction, verified by asserting window counts against
L minus w plus one for every protein and width. Coordinate convention between
IEDB one-based inclusive spans and the analysis index, verified by confirming
that every reference accession used has exactly the analysed length, 617 for H
and 550 for F. Leakage between selection and evaluation, not applicable since
no threshold is tuned on evaluation data. Filter order, verified by permuting
the length and ambiguous-residue filters. Record ledger, reconciled: 4,290
retrieved for H, 105 dropped for ambiguous residues, 4,185 analysed; 3,180
retrieved for F, 114 dropped, 3,066 analysed. Seed dependence, addressed by
reporting bootstrap intervals rather than single-seed point estimates.

## Known data-quality issue, not a code defect

A small number of H records carry a collection date earlier than the first
measles virus isolation in 1954. These are errors in the source records. They
are retained because collection year is not used in any reported analysis, and
they are declared here so that any future analysis using year filters them.

## Residual uncertainty

Genotype parser recall is now high but not complete, and records without a
genotype label are excluded from the genotype-stratified analysis. If labelled
and unlabelled records differ systematically, the genotype comparison inherits
that bias. This is stated in the manuscript limitations.

## Second audit round, 19 November 2026: panel scripts and the epitope coverage section

The first round covered the measles-only code. This round covers the panel
scripts, numbered 10 and above, and the panel epitope-coverage sweep. Eight
findings are recorded. Four are repaired and verified in this round, three
concern the coverage section and are not repaired, and one corrects an entry
in the first round.

**Finding 9. Seed order dependence in the panel analysis. Repaired.**
Script 21 created one generator at module scope and consumed it inside the
loop over antigens. Because the loop skips antigens already present in the
output file, a resumed run consumed the generator in a different order from a
fresh run, so the bootstrap draws and the matched-n subsample depended on how
many antigens a given invocation happened to skip. Each antigen now draws
from a generator seeded by a SHA-256 key over the master seed, the antigen
name and the purpose of the draw. Verification: a single-pass run was compared
field by field against a run interrupted after 17 antigens and resumed. 1181
fields, no differences.

**Finding 10. The matched-n analysis reported a single arbitrary draw.
Quantified; the reported values are superseded.**
The matched-n analysis drew one subsample of 1000 sequences per antigen. The
repair to finding 9 changed which 1000 sequences were drawn and moved the
tier Jaccard for SARS-CoV-2 N at width 9 from 0.7725 to 0.4891. Splitting the
effect by analysis block: across full-depth quantities the largest change was
0.0147 and the mean change 0.0039, consistent with bootstrap noise alone;
across matched-n quantities the largest change was 0.2834 and the mean change
0.0469. The subsample itself, not the bootstrap, carried the variance.
Script 24 now repeats the draw 30 times per antigen and reports the mean,
standard deviation and 2.5 to 97.5 percentile interval across draws. At width
9 the range across draws reaches 0.428 for RSV F and 0.372 for enterovirus
A71 VP1, with standard deviations up to 0.098. By this project's own
convention a quantity that moves with the draw is not a result, so every
previously reported matched-n value is withdrawn and replaced by the
across-draw distribution.

**Finding 11. The central diagnostic was not library independent. Repaired.**
The distinct score fraction, which is the horizontal axis of the score
resolution figure and the quantity the manuscript's argument rests on, was
computed by counting distinct values of floating-point window scores rounded
to twelve decimals. The window score is a mean of per-position modal
frequencies accumulated as a floating-point cumulative sum, so windows whose
scores are mathematically identical can differ in the final bits, and the
rounding then separates or merges them according to the order in which the
sum was accumulated. An independent base-R reimplementation agreed exactly on
every other deterministic quantity but disagreed on the distinct score
fraction for 15 of 62 antigen and width combinations, by 0.002 to 0.003.
Neither implementation was reliably the more accurate: for chikungunya E1 at
width 15 the Python value was the closer to the exact value and for RSV F at
width 9 both were wrong in opposite directions.
The repair removes floating point from the comparison. Every position of a
given sequence set shares the denominator n, so the modal frequency at a
position is an integer count over n and the mean modal frequency over a
window of width w is the integer sum of those counts over the window, divided
by w times n. Script 25 compares the integer numerators, so ties, the
distinct score count and tier membership are settled exactly, with no
tolerance. Bootstrap multiplicities are integers, so the same treatment
applies to the bootstrap replicates; the matrix product is carried in float64,
which represents every integer arising here exactly, and is rounded back.
Verification: 566 deterministic comparisons across all 39 panel targets
between the exact Python implementation and an exact base-R reimplementation,
no disagreements.

**Finding 12. A tolerance five orders of magnitude below the data's
precision. Repaired with finding 11.**
Bootstrap modal frequencies were accumulated in float32, whose relative
precision is about 1.2 times 10 to the minus 7, and were then compared using
a tolerance of 10 to the minus 12. The tolerance could not do what its value
implied, so tie detection within bootstrap replicates was governed by float32
rounding rather than by the tolerance. Tier membership in each replicate
feeds directly into the tier Jaccard, which is the primary metric. The
integer reformulation removes the tolerance entirely.

**Finding 13. The epitope database query under-recovered silently. Not
repaired.**
Script 22 filtered IEDB records by a colloquial virus name matched against a
field that holds current ICTV binomial names. Verified by direct query:
chikungunya virus records are stored under "Alphavirus chikungunya", SARS-CoV-2
under "SARS-CoV2", and poliovirus within "Enterovirus coxsackiepol". The
match is also case sensitive, so capitalised colloquial names failed where
lower-case substrings succeeded. Five organism caches returned zero records,
and six panel antigens were consequently recorded as having no usable
reference accession when the query had simply failed. One of the six is
SARS-CoV-2 spike, among the most heavily characterised proteins in the
database. The populated caches cannot be assumed complete for the same reason.

**Finding 14. The reference accession selection rule did not require the
record to be the right protein. Not repaired.**
The reference for each antigen was chosen as whichever accession carried the
most records and whose epitope spans fell under a hand-entered length. The
length was the modal length of the panel's own retrieved sequence set, not any
record's length, and was never read from a record. Each consequence below was
checked against the primary record on 19 November 2026.
Q8JUU5 is the haemagglutinin of A/Puerto Rico/8/34, an H1 subtype, 565
residues. It served as the reference for H1, H3 and H5 haemagglutinin, with
denominators 566, 566 and 567 and the same 137 records reported three times.
NP_775534.1 is the neuraminidase of A/Puerto Rico/8/34, an N1 subtype, 454
residues. It served as the reference for N2 neuraminidase, with denominator
469.
P11853 is rotavirus outer capsid glycoprotein VP7, 326 residues. It served as
the reference for both VP7 and VP4, with denominators 326 and 775. A 326
residue record cannot cover a 775 residue protein, and the reported VP4
coverage of 34.8 per cent is close to 326 divided by 775 times the VP7
coverage.
AAS49691.2 is a partial dengue type 2 envelope glycoprotein, 468 residues. It
served as the reference for all four serotypes, with denominators 495, 495,
493 and 495 and the same 151 records reported four times.
P20895.2 is RSV major surface glycoprotein G, 298 residues, reported with
denominator 321.
In total, nine of the 25 denominators matched no record's length and eight of
the 25 rows used a record for a different subtype, serotype or protein. Of 31
antigens, at most 21 carried an independent measurement.

**Finding 15. Partial records used as whole proteins. Not repaired.**
The reference records for Japanese encephalitis E, dengue E, West Nile E and
rubella E1 are annotated as partial, so their coordinate frames are not those
of the complete protein and positions are not comparable with a full-length
denominator.

**Finding 16. Correction to the first round.**
The first round recorded Q84850.1 as unfetchable. It resolves through the
UniProt record: respiratory syncytial virus fusion glycoprotein F0, 574
residues, matching the length that had been assumed. That entry was wrong and
is withdrawn. The attempt behind it had queried NCBI only.

**Consequence for the manuscript.** Findings 9 through 12 are repaired and the
affected quantities are recomputed. Findings 13 through 15 cannot be repaired
by substituting verified lengths, because the estimand itself was not well
defined: coverage of a reference protein requires that the reference be that
protein, that its length come from its record, and that epitope spans be
expressed in its coordinate frame. None of the three held. The panel-wide
coverage values and the figure panel built from them are withdrawn pending
either a rebuild on a reference fixed in advance per antigen with
sequence-level matching of each epitope peptide into that reference, or
removal of the panel-wide coverage claim from the manuscript. The
measles-specific epitope analysis of script 07 is unaffected: it was audited
in the first round, uses the measles reference records directly, and counts
each record once.

**Finding 17. Retrieval truncation at the request cap. Recorded, not a code
defect.** Two antigens returned exactly 20000 records, the retrieval cap:
influenza A H3 haemagglutinin and RSV F. Their sequence sets are therefore
truncated samples of the database rather than the whole of it, and every
quantity derived from them is conditional on that truncation. The ledger test
reconciles for all 39 antigens: of every retrieved record, those dropped are
attributed to a named rule, 785 and 1541 respectively for containing a
non-standard residue, 34 for dengue 2, 2 each for mumps HN and rubella E1,
none anywhere for length mismatch.

**Finding 18. The filter-order test is vacuous for the panel as run.
Recorded.** Permuting the length filter, the standard-residue filter and the
minimum-n filter changed no antigen's surviving set, and the first record's
length equalled the modal length for all 39. That result carries little
weight, because the download script had already written each FASTA at the
modal length, so the length filter had nothing left to do by the time the
analysis script applied it. The test establishes only that the analysis
script does not disturb an already filtered set. Whether the upstream modal
length selection is itself order free was not tested here.

**Finding 19. The primary metric depends on the unit of analysis, which was
never stated. Quantified.** The bootstrap resamples database records, and
many records are byte identical: measles H has 4185 records and 1023 distinct
sequences with one haplotype appearing 1209 times, and measles F has 3066
records and 287 distinct sequences with one appearing 690 times. Script 26
recomputes the tier Jaccard with the record as the unit, with the distinct
sequence as the unit, and with each haplotype's multiplicity capped at the
median. Across 62 antigen and width combinations the record-level value is
the higher in 55, by a mean of 0.036 and a maximum of 0.197. The largest
case is measles H at width 15, where the value moves from 0.893 with records
as the unit to 0.696 with distinct sequences as the unit. The width of the
95 per cent interval barely changes, 0.387 against 0.386 on average, so the
choice moves the location of the estimate rather than its precision.
The two quantities are not the same estimand: resampling distinct sequences
also reweights the modal-frequency profile that defines the reference tier.
Neither unit is wrong, and which one is appropriate follows from the target of
inference, whether that is the database as it stands or the set of observed
haplotypes. The defect is that the manuscript asserted one number without
stating the choice or reporting the alternative. Both are now reported.

### Classes checked and recorded clean

Counting and double counting, within the panel analysis. Tested by comparing
the accumulated sample size against the count of distinct record identifiers
at every step. No record enters a total more than once. Identical sequences
are retained deliberately, since they are separate database records;
their consequences are finding 19, not a counting defect.

Silent coercion and missing data. Tested by the ledger in finding 17, which
reconciles for all 39 antigens with every dropped record attributed to a
named rule.

Leakage between selection and evaluation. The tier depth k equals 20 and the
window widths are 9 and 15. These were fixed in advance from the typical
lengths of class I and class II peptide ligands and from the project's stated
intention to report a short candidate list, not chosen by inspecting the
stability results. No threshold in the pipeline is tuned on the quantity it
is later used to evaluate.

Off-by-one and coordinate conventions, within the panel analysis. Tested by
asserting the window count against its arithmetic expectation, L minus w plus
1, for all 39 antigens at both widths; all agree. Coordinate defects in the
epitope coverage sweep are findings 14 and 15.

### Numbers whose correctness could not be established

Every value in the panel epitope-coverage table, that is the usable
accession, reference length, record count, coverage percentage, positive
coverage percentage, mean density and maximum density for all 31 antigens.
Findings 13 to 15 apply. These are withdrawn rather than corrected.

The sequence sets for influenza A H3 haemagglutinin and RSV F are truncated
at the retrieval cap, so quantities derived from them are conditional on that
truncation and are not estimates of the database as a whole. Finding 17.

## Third audit round, 21 November 2026: the five-score analysis

The multi-score code was audited against the full defect-class list, including
the three classes added after the second round, with an executed test for each.
All classes passed; the register below records what was tested so that the
absence of a finding is evidenced rather than assumed.

Double counting. The BLOSUM62 sum over pairs was checked against a brute-force
enumeration of all pairs for five random columns of between 3 and 40
sequences. Exact agreement in every case. The closed form subtracts the
diagonal before halving, which is where an error of this class would appear.

Silent coercion. The dtype of every per-position score vector was asserted.
The modal and BLOSUM62 scores are int64 and the other three float64, so no
integer score is silently converted and no float score is truncated.

Score orientation. Each score was evaluated on a fully invariant column and on
a uniform column and required to be larger on the invariant one. All five
passed, which rules out a sign error that would invert a ranking.

Numerical precision. The canonicalization was tested on a constructed vector:
values separated by 1e-15 and 1e-14 are grouped, values separated by 1e-9 are
not, exactly equal values are grouped, the mapping is order preserving, and
integer input is returned unchanged. On real data the structural criterion was
applied to three antigens and three float-valued scores: every pair of windows
with identical multisets of per-position counts fell in the same group in all
nine combinations. For relative entropy and Jensen-Shannon divergence the
tolerance found exactly the structurally forced ties and no others, 16 pairs
for measles fusion protein and 32 for varicella-zoster virus glycoprotein E.
For Shannon entropy it found 1,979 and 123,382, which is not a defect: Shannon
entropy is symmetric in the residue counts, so positions of different
composition but equal entropy coincide. That difference is reported in the
manuscript as the mechanism by which scores differ in degeneracy.

Off-by-one. Window counts were asserted against L minus w plus 1 for four
protein lengths at both widths.

Seed dependence. The per-antigen key gives the same seed for the same key and
different seeds for different antigens, so run order cannot affect a draw.

Truncation. Rank-biased overlap is truncated at depth 400, leaving a residual
of 0.95 to the power 400, which is 1.2 by 10 to the power -9. Identical
rankings return 1 to within that residual.

External table. The BLOSUM62 matrix is loaded from its distributed data file
rather than transcribed. The file header records its provenance as matblas
from blosum62.iij, Blocks Database blocks_5.0, clustered at 62 per cent, in
half-bit units. The loaded submatrix was checked for symmetry, integrality and
three known entries.

Background composition. The background used by the relative entropy and
Jensen-Shannon scores is the aggregate residue composition of the 31 included
antigens, computed in this analysis and deposited. It was checked to sum to 1,
to be strictly positive at every residue, and to have length 20.

### Consequence for the previous version

The manuscript that reported a single score claimed a property of
conservation-based selection on the evidence of one statistic. That claim is
now supported for the degeneracy mechanism, which holds under all five scores,
and is replaced for the rest by a stronger and different finding: the choice
of score determines the selected set more than the sequence data do. Nothing
in the earlier single-score results was wrong, but the generalisation drawn
from them was not supported by the evidence then held.

### Correction to the third round, same day

The orientation test recorded above as passing was insufficient, and is
reclassified. It compared one fully invariant column against one uniform
column and required every score to be larger on the invariant one. All five
passed, and that establishes less than it appears to, because it fixes the
comparison at the two extremes and says nothing about columns of different
composition.

The fuller test is deposited as script 40. Within a fixed dominant residue,
raising that residue's frequency from 10 to 100 in steps of 5 increases every
score, with one exception: the BLOSUM62 score is not monotone in the frequency
of glycine, whose self-similarity of 6 is lower than several of its
cross-similarities. Across residues, 4,000 random variable columns were
compared against each of the twenty fully invariant columns, giving 74,040
comparisons. The modal frequency and Shannon entropy never rank a variable
column above an invariant one. Relative entropy does so in 9.14 per cent of
comparisons, Jensen-Shannon divergence in 4.91 and BLOSUM62 in 3.95. The
extreme case under relative entropy is a column of 97 tryptophans and 3
glutamines scoring 5.863 against 3.520 for a column completely invariant for
leucine.

This is not a coding defect. It is a property of the scores, and it was
missed because the test chosen was too weak to find it. The manuscript
asserted that all five scores are oriented so that a larger value means more
conserved and that this had been verified by test; that sentence overstated
what the test supported and has been corrected. The result is now reported in
Results, carried in Table 2 as a column, and used in the Discussion, because
it gives the mechanism for the between-score disagreement rather than a
restatement of it.

## Fourth audit round, 21 November 2026: the epitope recovery analysis

The withdrawn epitope comparison was rebuilt on a different principle and
audited before any of it was written up. All classes passed. Two items are
recorded that are not defects in the shipped code but belong in the register.

**Defect found and repaired during development.** The mapping initially marked
only the first occurrence of a peptide in a reference, using a single string
search. A peptide occurring twice would have been credited at one site only.
The repair finds every occurrence while still counting each database record
once. Rerunning after the repair changed no reported value, so no peptide in
these references occurs more than once in a way that alters window coverage,
but the code was wrong before the repair and would have been wrong on another
panel.

**Error in a test rather than in the code.** The first version of the
tie-aware rank-sum test asserted that scores of 2, 1, 1 and 0 with the first
two positive give 0.875 of the maximum, and wrote the expectation as 0.75.
Working the four pairs by hand gives one, one, one half and one over four,
which is 0.875, so the implementation was right and the test was wrong. The
test is corrected and a second hand-checked case added. A test that fails for
its own arithmetic is worth recording, because the opposite mistake would have
let a real defect through.

### Classes checked and recorded clean

Ties and arbitrary ordering. The recovery statistic was checked on four
constructed cases: all values tied gives one half, perfect separation gives
one, reverse separation gives zero, and two hand-worked mixed cases give
0.875. Ties contribute one half, so a degenerate score gains no advantage.

Double counting. A peptide placed twice in a constructed reference is found at
both sites, both spans are marked as covered, and the record increments the
mapped count once.

Chance matching. 20,000 random eight-residue peptides were tested against a
random sequence of 1,269 residues. None matched, consistent with the
analytical expectation near 2 by 10 to the power -8 per peptide, which
justifies the minimum peptide length of eight.

Null construction. A circular shift of the coverage mask preserves the
coverage fraction and the multiset of block lengths exactly and changes the
alignment, which was verified on a constructed mask with blocks of 20, 30 and
60 positions.

Off-by-one. Window coverage computed by cumulative sums was checked against a
brute-force mean over each window, and the window count against L minus w
plus 1.

Retrieval completeness. Every one of the twenty organism caches is marked
complete, with 76,928 distinct peptide records in total. Of those, 1,145 are
shorter than eight residues and none contains a non-standard residue; both
classes are discarded before mapping.

### Named limitation rather than a defect

Epitope coverage saturates. The median coverage of a reference by at least one
mapped peptide is 0.969 and reaches 1.000 for seven antigens, so 18 of 31
leave fewer than 20 windows in one class and cannot be tested. The analysis
rests on 13 antigens from seven families. This is a property of the database
and of where research attention has fallen, and no change to the code would
remove it.

## Fifth audit round, 3 December 2026: the deposit as shipped, and Monte Carlo error

This round audited two things the earlier rounds did not: whether the deposited
verification code runs against the deposited data, and whether the reported
bootstrap means are stable under the random seed.

### Defect 9. The R verification script skipped 31 of 33 targets without failing

R/verify_panel.R enumerated panel targets with the pattern "\\.fasta$", while
the deposit ships the panel as .fasta.gz. No file matched, the loop body never
ran for the panel, and the script completed normally reporting "36
deterministic comparisons, 0 disagreements". The two measles targets, which are
read from plain text files, were the only ones checked. A reader reproducing
the deposit would have seen a passing run that verified 6 per cent of what the
manuscript claims.

Test that exposed it: executing the deposited script against the deposited data
directory and comparing the row count of its output against the deposited
r_verification_exact.tsv, 37 lines against 567.

Effect on reported values: none. The original verification was run against
uncompressed files and its output is the deposited TSV. The defect is in the
deposit's reproducibility, not in the numbers.

Fix: an open_lines() helper in R/panel_functions.R opens gzip and plain input
alike, read_fasta and read_tsv_seqs both use it, the glob in verify_panel.R and
in crosscheck_bootstrap.R accepts .fasta and .fasta.gz, and verify_panel.R now
stops with an error when no sequence file matches, so the silent path is
closed.

Recomputed: 566 deterministic comparisons, 0 disagreements, and the output is
byte-identical to the deposited r_verification_exact.tsv after sorting.

### Defect 10. Bootstrap means were reported to three decimals without their Monte Carlo error

The five-score analysis used 400 bootstrap resamples and the exact panel
analysis 1,000. Per-antigen bootstrap means from those runs were reported to
three or four decimal places in Table 3, in the Results text and in Figure 5,
with no statement of Monte Carlo error.

Test that exposed it: the R cross-check placed measles fusion protein at width
15 consistently below the Python value across three independent runs, by about
0.010 against a single-run standard error of 0.004. Eight independent Python
runs at 4,000 resamples were then compared against the deposited single run.

What the test found, in two parts. First, the implementations agree. Eight
Python runs give a mean of 0.4624 with a standard error of 0.0006, and three R
runs give 0.4618, 0.4634 and 0.4636. The cross-language difference reported in
the manuscript was Monte Carlo error of the low-resample runs, not a difference
between implementations. Second, the deposited values are single draws whose
Monte Carlo error is not negligible where the score resolves poorly. Measured
standard error of the bootstrap mean at 400 resamples is 0.0002 to 0.0009 for
relative entropy, Jensen-Shannon divergence and BLOSUM62, and 0.0025 to 0.0049
for the modal frequency and Shannon entropy. The error is largest exactly for
the degenerate scores the manuscript is about, because the per-replicate
agreement has the widest spread there.

Effect on reported values: recomputed at 3,000 resamples, the Table 3 bootstrap
values for the two low-resolution scores move by up to 0.009. Measles
haemagglutinin under the modal frequency goes from 0.677 to 0.668 and under
Shannon entropy from 0.688 to 0.679; measles fusion protein goes from 0.330 to
0.337 and from 0.330 to 0.338. The three high-resolution scores do not move at
three decimals. No qualitative claim changes: the separation between the two
score groups is an order of magnitude larger than the correction.

Fix: Table 3, Figure 5 and the two sentences of Results that quote these values
now carry the 3,000 resample means, whose Monte Carlo standard error is below
0.0018 throughout and is stated in the table legend. Panel-wide quantities are
medians and rank correlations over 31 antigens and are unaffected at the
precision reported.

### Classes checked and recorded clean

Determinism. The deposited values reproduce exactly from the deposited code and
seed: running the deposited code path for the four measles bootstrap quantities
returned 0.5312, 0.4726, 0.6785 and 0.9000, matching panel_exact.json to the
last digit. The pipeline is reproducible; the question raised above is the
precision of a single draw, not its reproducibility.

Grid sensitivity of the resolution threshold. Thresholds computed on a 0.005
grid and a 0.001 grid differ by 0.004, below one grid step, and the threshold
sits at an observed data value rather than between observations.

Minimum cell count. The threshold is unchanged at minimum cell counts of 3, 5,
10 and 20.

Permutation control. In 2,000 permutations of the tie-breaking baseline against
score resolution, none produced a threshold at or below the observed 0.330, so
the rule is not an artefact of the pairing.

Ledger for the threshold analysis. 31 antigens by 5 scores gives 155
combinations, matching the recorded count, with no antigen entering twice and
the 14 families partitioning the panel exactly.

Seed stability of the threshold interval. Three independent cluster bootstrap
runs of 2,000 resamples each return the same interval, 0.190 to 0.365, to three
decimals.

### Numbers whose correctness could not be established

The Monte Carlo standard error of the panel-wide bootstrap means at 400
resamples was measured for the two measles antigens across all five scores and
both widths. It was not measured antigen by antigen for the remaining 29, so
the statement that panel medians are unaffected at the precision reported rests
on the measured range for measles and on the arithmetic of a median over 31
values, not on a direct measurement for every antigen.

### Defect 11. Six reported numbers traced to no deposited result file

A tracing pass extracted every numeric token from the manuscript source and
matched it against the values held in the deposited result files. Of 584
tokens, six data values matched nothing: the three excluded-target sequence
counts of Table 1, the two Immune Epitope Database peptide counts, and the
field count of the seed reproducibility check. Each was recomputed from the
deposited inputs.

Table 1. The inclusion rule was re-applied to all 39 retrieved targets from the
deposited sequence files. All eight exclusions and every modal length and
retained count reproduce, including the three that had no file: hepatitis E
virus ORF2 at 2,512 sequences, HIV-1 gp120 at 621 and measles nucleoprotein at
2,880. Deposited as results/untraced_numbers.json.

Epitope peptide counts. Recounting the cached organism files gives 76,928
records, of which 1,145 are shorter than eight residues, matching the
manuscript. The same files hold 76,289 distinct sequences, so 639 records are a
sequence already retrieved under another organism. The record is the unit of
retrieval and of the mapping ledger, and each antigen is mapped against its own
organism, so this is not double counting; both counts are now deposited so the
distinction is visible.

Seed reproducibility. The claim of 1,181 verified fields referred to an
artefact that was not deposited. The check was re-executed: the five-score
pipeline was run over the panel twice, once in a single pass and once one
antigen at a time in reverse order, and 1,160 numeric fields across the 29
antigens read from the panel files were compared. No field differed. The
manuscript now states the re-executed check and the deposited count.

### Defect 12 was not a defect: the pairwise epitope comparison

The ten pairwise comparisons of the epitope section also had no result file. A
first recomputation using a Wilcoxon signed-rank test over the 13 antigens
returned three surviving comparisons rather than the five the manuscript
reports, which looked like an error in the manuscript. It was an error in the
recomputation. The antigens fall into seven virus families, two of which
contribute three and four antigens, so a test treating them as independent is
the wrong test. Applying the convention used elsewhere in this analysis, a
bootstrap over families with a two-sided p by inversion and Holm correction
across the ten comparisons, reproduces the manuscript: five survive, four of
them against BLOSUM62, and the fifth is relative entropy against
Jensen-Shannon divergence at a median difference of -0.253. The quoted values
for the modal frequency against Shannon entropy, 0.055 at p 0.227, and against
Jensen-Shannon divergence, 0.242 at p 0.640, also reproduce. One digit was
corrected: the uncorrected p for the modal frequency against relative entropy
is 0.038, not 0.037, a difference within the Monte Carlo error of the bootstrap
p. Both analyses are deposited in results/epitope_pairwise_cluster.json so the
contrast between them is on the record, and the manuscript now states that
treating the antigens as independent would change the count from five to three.

### Tracing status at the close of this round

584 numeric tokens in the manuscript, 569 matched to a deposited result file.
The 15 unmatched are ten digit-of-a-DOI fragments, two reference page numbers,
the two occurrences of 256 in the name SHA-256, and the exponents -5 and -9.
No data value in the manuscript is now without a file behind it.

## Sixth audit round, 5 December 2026: a literature sweep and what it changed

A dated search of Consensus, PubMed and Crossref for work on tie-aware ranking
measures, conservation-score comparison and the reproducibility of
computational candidate shortlists returned six papers that the manuscript did
not cite, and three of them required new analysis rather than a citation alone.

### Finding 13. The closest prior comparison was uncited

Johansson and Toh applied 25 conservation and variation scores to 455
catalytic-site alignments and clustered them by Spearman correlation
(doi:10.1186/1471-2105-11-388). A comparison of conservation scores that this
manuscript did not cite is a gap a reviewer would find. It is now cited, and
the difference is stated: that comparison measured agreement with a rank
correlation and did not report how many distinct values a score takes.

### Finding 14. A rank correlation can report half agreement between identical data

Prompted by the above, the dependence of a rank correlation on tie-breaking was
measured rather than asserted. For each of the 155 antigen and score
combinations at width 9 the canonical window score vector was broken into ranks
twice with independent uniform keys and the two rank vectors correlated, 20
times. The median is 1.0000. The minimum is 0.4885, for varicella-zoster virus
glycoprotein E under Shannon entropy, where 0.016 of windows carry a distinct
score: a Spearman coefficient there reports roughly half agreement between two
analyses of the same numbers. Kendall tau-b on the scores and the tier Jaccard
index are exactly 1 in all 155. Deposited as
results/rank_metric_demonstration.json. This supplies the evidence for a
convention the project had adopted on argument alone.

### Finding 15. The best-resolving scores depend on a background that is chosen

A preprint reports that varying the comparator sequence set alone moves a
position's conservation call (doi:10.64898/2026.10.20.760363), which raised a
question the manuscript had answered only by speculation: an earlier draft
stated that a different background "would change the rankings" without
measuring it. Relative entropy and Jensen-Shannon divergence were recomputed
against each antigen's own composition in place of the panel composition. Over
124 antigen, score and width combinations the median tier Jaccard against the
panel-background result is 0.379, range 0.053 to 0.905, and the median
rank-biased overlap is 0.549, range 0.062 to 0.843. Changing the background
moves the selected windows about as far as changing the score does. The
speculation in the Discussion has been replaced by the measurement, and the
recommendation now asks for a second background alongside a second score.

A uniform background was examined first and set aside, correctly. Relative
entropy against a uniform background equals the logarithm of 20 minus the
position entropy, so it reproduces the entropy ordering and is not an
independent choice. The identity was verified numerically at a correlation of
1.0000000000 on all 31 antigens, in Python and again in R, before the
comparison was dropped. Reporting it as a background variant would have
restated the between-score result as though it were new.

### Finding 16. The operating threshold moves with the persistence parameter

Recent work on parameter selection for rank-biased measurement
(doi:10.1145/3805712.3809898) notes that the persistence parameter trades
weight at the top against sensitivity at depth. The resolution threshold was
recomputed at persistence 0.90, 0.95 and 0.98, giving 0.550, 0.330 and 0.250.
The ordering of the scores is unchanged at every value, but the threshold is a
property of the design. The manuscript now reports all three values rather than
the single number, and the Discussion says the quantity is to be recomputed for
a given design.

### Classes checked and recorded clean

The three new scripts were audited against tests with known answers before any
of their output was written up: a rank correlation between two tie-breaks is
exactly 1 on all-distinct scores and averages zero on all-tied scores; the sort
is descending; the self-baseline of the agreement measure is exactly 1 with no
ties and rises with the persistence parameter; the own-composition background
is a probability vector; the tier includes every window at or above the k-th;
each deposited summary statistic reproduces from its own row set; and the
ledgers are 155 and 124 combinations as recorded. Thirteen tests, no failures.

### Independent reimplementation

Four of the new results were reimplemented in base R and agree: the
all-distinct and all-tied limits of the rank correlation, the uniform
background identity at a correlation of 1.0000000000, and the direction of the
threshold with persistence. A one-command runner and written instructions were
added to the deposit so that the whole verification can be executed on an
ordinary computer with no packages installed.

### Numbers whose correctness could not be established

The preprint that prompted finding 15 could not be opened in full: the
publisher's site refused every route tried. Its abstract is the basis for the
statement that varying the comparator set moves a position's call, and the
manuscript cites it as a preprint. Nothing in this manuscript rests on its
numbers.

## Seventh audit round, 23 December 2026: reference currency and two wrong author names

### Defect 17. Two author names in reference 20 were wrong

Reference 20 was cited from the arXiv record as "Guo C, Chen H, Zhang Y, Wang Z". The
published paper lists Chengkun Guo, Han Chen, Yilin Zhu and Yingrui Li. The third
and fourth surnames were wrong. The record was taken from a search result and not
checked against the publisher, which is the defect class this project has recorded
four times before. Corrected, and the citation now points to the published version:
CEUR Workshop Proceedings volume 4341, paper 2, from the FRAME 2026 workshop held
on 28 September 2026 in Minneapolis and published on 26 November 2026, read from
the publisher's own volume index and paper.

### Defect 18. Reference 15 omitted a group author

PubMed and Crossref both list IEDB Curation Team Members as the fourth author of
the IEDB 2024 update. The reference listed the first six individual authors and
skipped the collective. Corrected.

### Finding 19. A stability framework for exactly this problem was uncited

A literature sweep found Liang, Soloff, Barber and Willett, Assumption-free
stability for ranking problems, Transactions on Machine Learning Research,
published 1 November 2026. They define the inflated top-k, which returns a set of
size k or larger whenever the scores leave the boundary ambiguous, and prove
stability with no distributional assumptions. The score-equivalence tier used
throughout this manuscript is the exact-tie case of that operator, with the
tolerance set to zero. The connection is now stated in Methods, and the paper is
cited as reference 24.

The same paper reports that its authors added a shrinkage term to the Netflix
scores specifically to avoid frequent exact ties, because the instability of
top-k selection under ties depends on the tie-breaking rule rather than on the
data. That is the regime this manuscript measures, so the two results are
complementary rather than competing, and the Discussion now says so.

### Checked and clean

All 23 DOIs of version 8 were re-resolved independently of the scheduled checks:
every one is registered, none is retracted, and no correction, erratum or
expression of concern was returned. The 24th reference was verified the same way.

### Verification re-executed in full on 23 December 2026

R 4.3.3. Manifest verified. 566 deterministic comparisons between the Python and
base R implementations, 0 disagreements. Bootstrap quantities agree within Monte
Carlo error. All six tests of the December analyses pass. The run log is deposited
as results/r_verification_run_2026-12-23.log.

### Not read in full

The Karagol preprint, reference 21, remains unread beyond its abstract; the
publisher's site refused every route tried in two separate sessions. Nothing in
this manuscript rests on its numbers.

## Eighth audit round, 23 December 2026: merge of the externally revised draft

A revised manuscript was supplied for comparison. Whole-document similarity
against version 9 was 0.40: the abstract and discussion were rewritten, the
introduction, results and methods lightly edited, and the reference list
substantially changed.

All 517 numeric tokens of the supplied draft were traced against the deposited
result files. Four were untraced and all four are expected: the two occurrences
of 256 in SHA-256 and the exponents -5 and -9. No value in that draft was
fabricated, and its claim that BLOSUM62 recovered mapped regions less well than
each of the other four scores was checked against
results/epitope_pairwise_cluster.json and is correct: all four comparisons
involving BLOSUM62 survive Holm correction at p 0.0010, and relative entropy
against Jensen-Shannon survives at 0.0012 with a median difference of -0.253.

Two results sections had been deleted from that draft: the rank correlation
demonstration and the background dependence finding, together with the
persistence sensitivity values and the verified uniform-background identity.
Both were retained in this version, since the first answers the closest prior
art and the second is what qualifies the recommendation.

Seven references had been removed and eight added. Of the eight, four were
verified against PubMed and adopted as references 25 to 28: Steegen 2016 on
multiverse analysis, Rigo 2022 on SARS-Arena, Bui 2007 on epitope conservancy
and Wong 2020 on alignment reporting. None carries a retraction or erratum
publication type. Four were rejected. Scheffer 2026 covers adaptive immune
receptor data and is not the correct citation for the linear epitope records
used here, so the IEDB database citation was retained. NetMHCpan-4.2 and the two
measles neutralizing-antibody papers were rejected because this manuscript makes
no claim about binding, immunogenicity or protection and citing them would
invite one.

Three limitations from the revised draft were adopted because they are correct
and were not stated as sharply before: windows without a mapped record are
unannotated rather than experimentally negative, comparisons that did not
survive correction do not establish equivalence, and database coverage reflects
the assays curated. The unit-of-analysis point was also adopted, with the
conservancy tool cited.

The supplied draft introduced 33 en dashes, some of them in compound terms
rather than numeric ranges. This version contains none.

## Ninth audit round, 23 December 2026: the deposit does not run from the deposit, and the five-score table had never been checked outside Python

### Defect 19. Deposited scripts carried the paths of the authors' working directory

The fifth round found that the R verifier globbed `.fasta` while the deposit
ships `.fasta.gz`, matched nothing, and reported a passing run over 2 targets
instead of 33. That fix was applied in R only. The same class was never searched
on the Python side, and it was present there in a wider form.

Test that exposed it. Rather than reading the scripts, a scan was written that
resolves every path literal, `os.listdir` argument, `open` argument and
extension glob in each deposited script against the deposited tree, and reports
those that cannot resolve. Before repair the scan reported 122 unresolvable
references in 35 of the 52 deposited scripts. The deposited target-discovery
line was then executed directly against `data/panel`: it returned 0 of the 31
panel antigens, fell back to the two measles sequence files read from
`results/`, and raised no error. Scripts 36, 43 and 44 returned no targets at
all.

Causes, all of them the working directory rather than the analysis. The results
directory was named `results_exact/` during the work and `results/` in the
deposit, 75 references. Twenty-one references were absolute paths beginning
`/home/claude/antigen-selection-reproducibility/`. Thirteen target-discovery
lines required the `.fasta` extension and thirteen stripped a fixed six
characters to form the antigen name, which is wrong for `.fasta.gz`. Six
references loaded BLOSUM62 from `/tmp/veri/blosum62.npy` and five loaded the
virus family map from `/tmp/veri/taxonomy.json`, neither of which is inside the
deposit. Three scripts globbed `data/` rather than `data/panel/`. Ten referred
to `cache_pep` rather than the deposited `cache_pep_manifest`. The FASTA and
TSV readers opened their input with `open`, which cannot read a gzip member.

Effect on reported values: none. The deposited results were computed when those
files were uncompressed and in the working layout, and the 566 deterministic
comparisons of the fifth round reproduce them exactly. What the defect destroys
is reproduction by anyone else. A reader who downloads the deposit and follows
the README obtains a two-antigen run that exits with status zero.

Both external inputs were found to be deposited under other names. The matrix
`/tmp/veri/blosum62.npy` is `results/blosum62_submatrix.npy` and
`/tmp/veri/taxonomy.json` is `results/virus_family_taxonomy.json`, which holds
31 antigens across the 14 families the manuscript reports. No input data is
missing from the deposit.

Fix: target discovery now accepts both extensions through an `_isfa` predicate,
the antigen name is formed by an `_stem` helper that strips either extension,
the sequence readers open through an `_o` helper that selects `gzip.open` for a
`.gz` member, the two external inputs point at their deposited equivalents, the
results directory and the absolute paths are deposit relative, and
`51_trace_numbers.py` takes the manuscript source from `MS_SRC` with the
deposited `manuscript/content_v10.js` as its default. Thirty-seven scripts were
modified. The scan now reports 0 unresolvable references in 52 scripts, and
every script compiles.

Verified by execution, not by the scan. The repaired `35_multiscore.py` was run
against the gzipped deposit with output directed to a scratch directory. It
analysed 31 antigens. Every deterministic field was then compared against the
deposited `multiscore.json`: 2,232 fields, 0 disagreements, across all 39
entries including the 8 excluded targets. The panel background composition,
which the script recomputes when it is absent, reproduced the deposited residue
counts exactly at 50,973,967 residues and a maximum absolute frequency
difference of zero.

### The five-score table had never been verified outside Python

The R verifier covered the modal frequency pipeline alone: the deterministic
panel quantities and the tier Jaccard bootstrap, 566 comparisons. Table 3,
Figure 5 and the decomposition in the Results report `rbo_self_baseline`, the
degeneracy gap and `rbo_bootstrap_mean` over five scores, and no R file
implemented rank-biased overlap in any form. The quantities carrying the
central claim had been computed by one implementation only.

`R/verify_multiscore.R` now implements, in base R and without packages, the
five per-position scores, the window sum, the canonicalization at 1e-12 by
single linkage, the score-equivalence tier, and expected rank-biased overlap
under uniform tie breaking in closed form. It reads the deposited BLOSUM62
matrix directly from its NumPy container through a base R reader for that
format, and checks the matrix before using it: it is symmetric and agrees with
nine known BLOSUM62 entries.

Deterministic result: 2,232 fields compared over 31 antigens, 5 scores and 2
widths, 0 disagreements. This includes the tie-breaking baseline and the
degeneracy gap. The canonicalization is also shown to be implementation
independent, because the three logarithmic scores yield identical
distinct-score counts in both languages at a tolerance of 1e-12 despite summing
logarithms in different orders.

Stochastic result: the bootstrap mean of rank-biased overlap was computed in R
at 400 resamples for both measles antigens, all five scores and both widths,
and compared against the 3,000 resample values that Table 3 reports, using the
combined Monte Carlo standard error of the two estimates. All 20 comparisons
fall within two combined standard errors. The largest absolute difference is
0.0071 and the largest standardised difference is 1.75.

The same 20 R values compared against the 400 resample column still held in
`multiscore.json` fall within two combined standard errors in only 16 of 20
cases, with a largest standardised difference of 2.50, concentrated in the
modal frequency and Shannon entropy at width 9. This reproduces the fifth
round's Monte Carlo finding from a second implementation: the apparent
cross-language disagreement is the error of a low-resample single draw and
disappears against the converged value.

### Defect 20. Table 3 does not say which deposited file its bootstrap column comes from

The legend states correctly that the bootstrap values are means over 3,000
resamples and gives their Monte Carlo error. It does not name the file. A reader
who checks Table 3 against `results/multiscore.json`, which is the obvious file
and the one holding every other quantity in the table, finds the 400 resample
column and disagreements of up to 0.010. The 3,000 resample values are in
`results/bootstrap_mcse.json`.

Effect on reported values: none. Effect on traceability: a reader cannot match
the table to the deposit without being told where to look, which is the
condition this project treats as a defect.

Fix: the data availability statement and the deposit README now state that the
bootstrap column of Table 3 and the corresponding values in Figure 5 trace to
`results/bootstrap_mcse.json`, and that `results/multiscore.json` holds the
400 resample panel-wide run from which the deterministic columns are taken.

### Classes checked and recorded clean in this round

Input data completeness. Every external input referenced by the scripts is
present in the deposit, under the names recorded above. No analysis input is
absent.

Deposited matrix identity. The BLOSUM62 submatrix is symmetric, integer valued,
and agrees with the published matrix at the nine entries checked, including the
full diagonal positions tested.

Silent fallback. The repaired discovery path now raises where it previously
returned a short list, both in `R/verify_multiscore.R`, which stops when no
sequence file matches, and in the scan that is retained for future rounds.

## Tenth audit round, 23 December 2026: four independent reviewers, and three false claims in the ninth round

Four reviewers were run independently on the manuscript and the deposit, each
reading the files rather than this register, and none told what the ninth round
had found. Three of them converged on findings the ninth round had missed, and
two of them found that the ninth round's own entry was wrong. Those corrections
come first.

### Correction 1. The ninth round claimed the absolute paths were made deposit relative. They were not.

Defect 19 recorded that "the results directory and the absolute paths are
deposit relative". The substitution applied matched the string
`/home/claude/antigen-selection-reproducibility/` with a trailing separator and
therefore missed five scripts that assign the same path without one:
`52_deposit_untraced.py`, `56_rank_metric_demonstration.py`,
`57_background_sensitivity.py`, `58_persistence_sensitivity.py` and
`60_deposit_path_scan.py`. These produce four deposited result files, among
them `untraced_numbers.json`, which is the sole source of Table 1, and
`background_sensitivity.json` and `persistence_sensitivity.json`, which block 4
of `run_verification.sh` verifies. A reader could therefore not regenerate
Table 1, and block 4 verified results the reader could not produce.

This is the same failure mode as the defect it was repairing: a substitution
matched on one spelling of a path and missed another, exactly as the fifth
round's glob matched one spelling of an extension.

### Correction 2. The scanner built to detect this defect class could not detect it.

`60_deposit_path_scan.py` classified an absolute path as resolvable when
`os.path.exists` returned true on the machine running the scan. Run inside the
container where that path exists, it reported zero unresolvable references
across 53 scripts while five of them could not run anywhere else. The
instrument was structurally incapable of detecting the class it was written
for, which is why the defect survived the repair and the ninth round recorded
a clean result.

Fix: an absolute path literal in a deposited analysis script is now treated as
a defect by definition, whether or not it resolves. The scanner distinguishes a
standalone path from a fragment concatenated onto a root variable, and ignores
regular-expression literals. The five scripts now derive the deposit root from
their own location, with a `DEPOSIT_ROOT` override.

Verified by execution rather than by the scan. The deposit was copied to a path
that had never been used, `/tmp/depaudit/relocated/deposit-elsewhere`, and the
two sensitivity scripts ran there with exit status zero. The test that
distinguishes reading the copy from reading the original was then run: one input
was deleted from the copy while the original retained it, and the script failed
naming the copy's path, which establishes that it reads its own deposit and does
not silently cross-read another.

### Correction 3. The ninth round's cross-language figure was computed on a wrong premise.

The ninth round reported that the base R bootstrap at 400 resamples agreed with
the column in `multiscore.json` in only 16 of 20 comparisons, with a largest
standardised difference of 2.50, and attributed the shortfall to the Monte Carlo
error of a low-resample single draw. The premise was that the deposited column
rested on 400 replicates, which is what the file records. It rests on 200, for
the reason given under defect 22 below. Treating the Python side correctly, the
agreement is 19 of 20 within two combined standard errors with a largest
standardised difference of 2.04. The ninth round overstated the disagreement.

The comparison against the 3,000 resample column of Table 3 is unaffected and
stands at 20 of 20 with a largest standardised difference of 1.75, because
`50_bootstrap_mcse.py` uses every replicate it draws.

### Defect 21. Five scripts could not run outside the authors' container

Recorded under corrections 1 and 2 above, which hold the test and the fix.

### Defect 22. The rank-biased overlap and Kendall tau bootstrap means rest on 200 replicates, not the 400 the file records

In `35_multiscore.py` the resampling loop runs over 400 replicates and appends
the tier Jaccard on every iteration, while appending the rank-biased overlap and
the Kendall tau-b only under `if i<200`. The deposited field `B` is 400 for
every antigen and the Methods state 400 replicates.

Effect on reported values. `tier_jaccard_bootstrap_mean` is a 400 replicate mean
and is correct. `rbo_bootstrap_mean` and `kendall_tau_b_bootstrap_mean` are 200
replicate means. These carry the within-score column of Table 2, the panel
median quoted in the abstract, the sampling term throughout, the Q1 gap
statistic with its interval, and Figures 1 and 2. The affected quantities move
by roughly 0.004 to 0.008, which is far smaller than the separations the paper
discusses, so no qualitative claim changes, but the stated replicate count is
wrong and the third decimals of Table 2 move. Table 3 and Figure 5 are not
affected, because they come from `bootstrap_mcse.json`.

This defect also explains correction 3 and supersedes the ninth round's
attribution of that shortfall to single-draw Monte Carlo error.

Not yet fixed. Either the guard is removed and `multiscore.json` regenerated at
400 replicates, which cascades into Table 2, the abstract, the Q1 statistic and
four figure panels, or the Methods and Table 2 state 200. This is an author
decision and is recorded here as open.

### Defect 23. The Table 3 legend states a Monte Carlo bound the deposited file contradicts

Found independently by three of the four reviewers. The legend states that the
Monte Carlo standard error "is below 0.0002 for relative entropy,
Jensen-Shannon divergence and BLOSUM62 and reaches 0.0018 for the modal
frequency and Shannon entropy". Table 3 reports window width 9. At width 9 and
3,000 replicates, `bootstrap_mcse.json` gives 0.00035 for measles
haemagglutinin under relative entropy, 0.00025 under Jensen-Shannon divergence
and 0.00044 for measles fusion protein under Jensen-Shannon divergence, so
three of the six values exceed the stated bound and the largest is more than
twice it. The figure 0.0018 belongs to width 15; the maximum at width 9 for the
modal frequency and Shannon entropy is 0.00173.

Fix: state the bound for width 9 alone. The correct statement is at most 0.0005
for the three high-resolution scores and at most 0.0018 for the other two.

### Findings referred to the authors rather than repaired

The reviewers raised findings that change what the paper claims and are not
mine to settle. They are recorded here so that the register carries them
whatever is decided.

The epitope recovery analysis may be circular. Peptides are mapped by exact
substring match into each antigen's per-position modal consensus, so a peptide
maps only where every one of its residues is the modal residue, and the
probability of mapping is a monotone increasing function of the conservation
the analysis is evaluating. The reviewer measured that gradient on the
deposited panel and reported a Spearman correlation between 0.89 and 1.00 in
all 13 analysed antigens. Removing the filter, by mapping a peptide where it
occurs in any observed sequence of the length-matched set, was reported to
saturate the six antigens with the highest recovery. The circular-shift null
does not control for this, because it randomises the position of the mask while
leaving the mask a conservation-derived object. The paper's negative
conclusion, that the epitope evidence cannot select among the scores, survives
and is strengthened. The positive claims do not.

The IEDB retrieval applies no assay-outcome filter, so records with no positive
assay enter the coverage masks. The reviewer reran the deposited query and
reported that the proportion of records with no positive assay is 39.0 per cent
for measles, 39.0 per cent for influenza A and 38.2 per cent for SARS-CoV-2.

The resolution threshold of 0.330 is set by the position of a single antigen and
score combination, its cluster bootstrap mean is 0.3018 against a point estimate
of 0.330, and the count of failing antigens under the modal frequency ranges
from 8 to 16 across the reported interval. The permutation control offered in
its support cannot fail, because under permutation the proportion meeting the
baseline is approximately constant and below the criterion at every threshold.

The Holm correction is applied across three separate families, not the single
family of fourteen the Methods declare, and two tests appear in two families
under two different adjusted p-values. Nine of the fourteen p-values in the
primary family sit at the resampling floor of one over the resample count and
are reported as equalities. The equivalence test is specified against a
smallest effect size of interest of 0.2 while the narrowest 90 per cent
interval in the deposit has a maximum absolute bound of 0.389, so it could not
have returned equivalence whatever the data showed.

`30_figures_exact.py` does not regenerate the deposited Figure 1. The deposited
figure is the correct one and matches `cluster_aware_inference.json`; the script
recomputes the annotation by pooling 62 antigen and width combinations, which
counts each antigen twice, and prints a p-value that ignores the family
clustering. Running the deposited figure scripts overwrites a correct figure
with a wrong one.

The legacy measles-only pipeline, which the README still presents as the run
order that "reproduces every reported value exactly", computes window scores by
cumulative-sum differencing on a float32 array and inflates the distinct-score
count for haemagglutinin 9-mers from 368 to 440. The manuscript does not use
these values. The README quotes them.

`50_bootstrap_mcse.py` reconstructs its helper functions by executing the first
150 lines of `35_multiscore.py`, which truncates a function before its return,
so the script fails and `bootstrap_mcse.json` cannot be regenerated from the
deposit as it stands.

The epitope analysis cannot be rerun at all, because `cache_pep_manifest/` is
an empty directory and the peptide sequences and coverage masks are not
deposited.

### Defect 22 closed, 24 December 2026

The replicate guard was removed from `35_multiscore.py`, which now records
`B_rbo`, `B_tau` and `B_tier` explicitly, and `multiscore.json` was regenerated
at a true 400 replicates.

Verification that the regeneration changed only what the guard suppressed. All
2,232 deterministic fields are identical to the previous file. The tier Jaccard
bootstrap mean, which already used every replicate and therefore must not move,
shifts by exactly 0.0000 in all 310 antigen, score and width cells. That control
establishes that the seeding is unchanged and that the only difference is the
replicates the guard had withheld.

Effect on reported values. The rank-biased overlap bootstrap mean has a median
shift of 0.0000 and a largest shift of 0.0111, exceeding 0.01 in 3 of 310 cells.
The Kendall tau-b bootstrap mean shifts by at most 0.0039. Downstream,
`between_score_agreement.json` is unchanged in all 1,240 fields, and
`multiscore_inference.json` changes in 11 of 176 fields, all of them in the Q1
gap: the width 9 point estimate moves from 0.8364 to 0.8358 and the width 15
point estimate from 0.8251 to 0.8255. No p-value and no rejection changes.

Effect on the manuscript. All five within-score values in Table 2 move at three
decimal places: 0.563 to 0.566 for the modal frequency, 0.552 to 0.558 for
Shannon entropy, 0.989 to 0.988 for relative entropy, 0.966 to 0.965 for
Jensen-Shannon divergence and 0.980 to 0.981 for BLOSUM62. The Results sentence
quoting the same five values is updated. The Q1 gap at width 15 moves from 0.825
to 0.826; at width 9 it still prints 0.836. Figure 5 is unchanged at the pixel
level, which confirms that Table 3 does not depend on this file.

### Defect 24. The Methods asserted that no rank-based metric was used

The sentence "Rank-based metrics were not used anywhere in this analysis" is
false as written, because rank-biased overlap carries every headline number.
The intended meaning was that no metric was computed from tie-broken rank
positions. Replaced with a statement that says that, and that rank-biased
overlap is used in its expected form under uniform tie breaking, which is a
function of the score vector rather than of any one tie break.

### Defect 25. An empirical claim about practice with no evidence behind it

The threshold section ended "The score most often used for this purpose is the
score that most often fails the condition." The manuscript nowhere establishes
which score is most often used, and no census of published pipelines was
performed. The sentence is removed.

### Defect 26. The figure script did not regenerate the figure it is deposited to produce

`30_figures_exact.py` recomputed the Figure 1a annotation with
`scipy.stats.kendalltau` over pooled rows spanning both widths, which counts
each antigen twice, and printed a p-value that ignores the virus-family
clustering. The deposited figure was correct and the script was not, so running
the deposited figure scripts replaced a correct figure with a wrong one. The
script now reads the width 9 estimates and their cluster bootstrap intervals
from `cluster_aware_inference.json`. Regenerated and inspected: the annotation
reads degeneracy tau-b -0.77 with interval -0.88 to -0.60 and sampling tau-b
0.10 with interval -0.30 to 0.51, over 14 virus families, which matches the
inference file.

### Defect 27. The Monte Carlo script could not be rerun from the deposit

`50_bootstrap_mcse.py` reconstructed its helpers by executing the first 150
lines of `35_multiscore.py`. The panel driver sits at line 155, so the slice
truncated `boot_counts` before its return, the function returned None, and the
script failed. `bootstrap_mcse.json`, which is the source of the Table 3
bootstrap column, therefore could not be regenerated. The split is now on the
panel driver itself rather than on a line number.

### Defect 28. My own repair introduced a definition below its first use

The helper prelude added in round 9 was inserted after the last import within
the first sixty lines. In `36_between_score_agreement.py` that placed it below
the target-discovery line that uses it, so the script raised NameError. One
script was affected, found by checking every script for a prelude defined after
its first use, and the prelude was lifted above the first import.

### Deposit hygiene addressed in this round

The README carried two conflicting "Headline results" sections advertising
conclusions the manuscript no longer makes, including a U-shaped relationship
with a quadratic R squared of 0.523 that was withdrawn, and the inflated
distinct-score counts from the legacy pipeline. Both sections are replaced by
one section carrying only deterministic quantities that are verified exactly
against base R, and by a section naming the superseded files and stating the
float32 defect in `03_analysis.py` with the exact counts, 368 against 440 for
haemagglutinin 9-mers and 146 against 149 for fusion protein 9-mers.

`HOW_TO_RUN_R.md` promised four blocks where the script prints five, instructed
the reader to change directory into a personal cloud folder naming the author's
institution, and referred to an archive version that is not the current one. All
three are corrected, and the raised-resample invocation is documented.

## Eleventh audit round, 24 December 2026: the epitope recovery claim does not survive its own mapping rule

### Defect 29. The peptide mapping conditioned the label on the quantity being evaluated

The deposited epitope analysis mapped each IEDB peptide by exact substring match
into the antigen's per-position modal consensus. A peptide therefore maps only
where every one of its residues is the modal residue, so the probability that a
real peptide maps is an increasing function of windowed modal conservation,
which is the quantity the comparison evaluates. The circular-shift null does not
control for this: it randomises where the coverage mask sits while leaving the
mask itself a conservation-derived object.

Test that exposed it. The records were retrieved again, from this session and
not inherited, by `61_iedb_retrieve_with_assay.py`, and the recovery statistic
was recomputed by `62_epitope_mapping_audit.py` under both mapping rules and
with and without a positive-assay restriction. Because the sequence sets are
length matched and ungapped, the filter is removed with no alignment step: a
peptide found at any offset in any observed sequence already sits in the
consensus frame.

Result, in units of the null standard deviation, median over testable antigens
at width 9:

  consensus mapping, all records    13 testable   2.01 2.00 1.66 1.94 1.40
  consensus mapping, positive only  18 testable   1.62 1.66 1.39 1.64 1.16
  observed mapping, all records      6 testable   1.13 1.08 0.68 0.64 0.73
  observed mapping, positive only   12 testable   0.60 0.64 0.27 0.32 0.71

in the order modal, Shannon, relative entropy, Jensen-Shannon, BLOSUM62. The
first row reproduces the deposited analysis, whose medians are 2.17, 2.02, 1.59,
1.98 and 1.52 over the same 13 antigens, which establishes that the
reimplementation is faithful and that the comparison between rows is valid.
Under the deposited rule 7 of 13 antigens exceed 1.96 under the modal frequency.
Under the corrected mapping none does, in either assay variant.

Effect on reported values. The claim that all five scores recover
experimentally supported regions above a block-structure null is withdrawn. The
pairwise comparison that placed BLOSUM62 below the other four on this criterion
is withdrawn with it, because it rests on the mapping rule rather than on the
records. Setting BLOSUM62 aside now rests on monotonicity alone. The negative
conclusion, that the epitope evidence does not separate the scores, holds in
every variant and is strengthened.

### Defect 30. The retrieval discarded the assay outcome

`42_iedb_retrieve_peptides.py` selected `parent_source_antigen_names` but wrote
only structure identifier and sequence to its cache, and placed no constraint on
`qualitative_measures`. A record tested and found negative therefore entered the
coverage mask on the same footing as one with a positive assay.

Measured from this session's own retrieval of all twenty organism groups: the
proportion of records with no positive assay recorded is 39.0 per cent for
measles morbillivirus, 39.0 per cent for influenza A virus, 38.2 per cent for
SARS-CoV-2, 55.8 per cent for human respiratory syncytial virus, 56.5 per cent
for human cytomegalovirus, 63.4 per cent for Enterovirus alphacoxsackie, 73.0
per cent for Japanese encephalitis virus and 73.3 per cent for Alphavirus
chikungunya, with a minimum of 5.0 per cent for mumps orthorubulavirus. Counts
and dates are in `results/iedb_assay_manifest.json`.

### Defect 31. Two reference entries carried factual errors

Reference 23 named Culpepper JS, who is not an author of that paper, and omitted
Mallia A, who is. Crossref returns Moffat A, Mackenzie J, Mallia A, Petri M.
This is the same failure mode as defect 17 at reference 20, surviving at a
different entry. Reference 6 gave the publisher as ACM in New York; the DOI sits
in the ACM prefix but the paper was published by the International World Wide
Web Conferences Steering Committee in Geneva. Both corrected and verified
against Crossref on 24 December 2026.

### Open, and not repaired here

The reference list is correct NLM Vancouver but is not in the form Frontiers
asks for. In-text citations use square brackets where the journal asks for
parentheses, in 40 places. References are not numbered in order of first
mention, which the journal requires, and correcting that is a renumbering of all
28 entries and every in-text citation. Entry punctuation follows NLM rather than
the journal's own examples. None of these is an error of fact; all three are
conversions that should be applied in one pass with a verification step, because
renumbering is where stale numbers survive.

### Reference list brought to the journal's own form, 24 December 2026

Three requirements were checked against the Frontiers author guidelines rather
than assumed. The guidelines state that in-text citations are identified by
Arabic numerals in parenthesis, that square brackets are reserved for physics
and mathematics articles, and that references are numbered according to the
order they appear in the text. The manuscript used square brackets in 40 places
and its list was out of first-mention order at seven transitions.

Renumbering is where stale numbers survive, so it was done programmatically and
checked programmatically. `manuscript/renumber_references.js` walks the text
fields in the order `build.js` emits them, derives the first-mention order,
refuses to proceed unless the cited set is exactly 1 to 28, applies the mapping
to every citation and reorders the list. `manuscript/verify_references.js` then
checks the result against the previous version by the identity of the work
rather than by its text, because the entry punctuation also changed:

  field count unchanged                                251
  every citation still resolves to the same DOI        251 fields
  the set of 28 cited works is unchanged
  no duplicated work
  each entry numbered by position
  first mention order is 1 to 28
  no square-bracket citations remain
  every doi has a space after the colon
  no entry left in NLM year form

Twenty-six of the 28 references moved. The mapping is deposited at
`results/reference_renumbering_map.json` and the verification output at
`results/reference_verification_2026-12-24.log`.

Entry punctuation was converted from NLM to the journal's own examples: the year
in parentheses after the journal abbreviation, volume and pages separated by a
colon, issue numbers dropped, abbreviated end pages expanded, and a space after
`doi:`. The conversion was verified entry by entry to preserve every DOI, the
leading author and title text, and every year. Access dates were added to the
two entries whose locator is a URL, which the guidelines' own preprint example
carries.

## Twelfth audit round, 24 December 2026: three independent reviewers, and three checks of ours that could not fail

Three reviewers were run against a frozen read-only snapshot, each told what the
previous round found and instructed to establish for itself which points were
actually closed. All three returned major revision. Their most important finding
is not any single number. It is that three of the checks this project relies on
are constructed so that they cannot fail, which is the defect class the
manuscript itself is about.

### Defect 32. The control offered for the 400-replicate regeneration was a tautology

The eleventh round reported, as evidence that the regeneration changed only what
the guard had suppressed, that the tier Jaccard shifts by exactly 0.0000 in all
310 cells. In `35_multiscore.py` the bootstrap count matrices are drawn once per
antigen, before the score loop, and the removed guard touched only the
rank-biased overlap and Kendall tau accumulators. The tier Jaccard therefore
could not have moved whatever the regeneration did, and the same control would
have passed had the replicate count simply been relabelled without recomputing
anything. The companion observation, that `between_score_agreement.json` is
unchanged in all 1,240 fields, is the same error: that file performs no
resampling.

What does establish the regeneration is a field-by-field recomputation by an
independent implementation. A reviewer ran one and reproduced 40 of 40 cells
exactly across four antigens, five scores and two widths, including the
intervals. That is the evidence; the zero-shift control is withdrawn.

### Defect 33. The path scanner looked in one directory, so three repairs were reported complete when they were not

`60_deposit_path_scan.py` globbed `scripts/*.py` only. The ninth, tenth and
eleventh rounds each reported zero unresolvable references on the strength of
it. Widened to `scripts/`, `scripts_panel_v3/`, `R/`, `manuscript/` and the
top-level shell scripts, and taught to recognise `os.path.expanduser`, it
reports 37 unresolvable references in 18 of 103 files. Among them,
`scripts_panel_v3/29_rbo_selfbaseline.py` still carries
`/home/claude/antigen-selection-reproducibility/results` in exactly the
no-trailing-separator spelling that correction 1 of the tenth round identified
as the one the substitution missed, and `scripts_panel_v3/30_figures_exact.py`
still reads `results_exact/`. The ten manuscript build scripts carry an absolute
figure directory and write outside the deposit.

A reviewer also planted six absolute paths in a probe script: the rebuilt
scanner detected four. It missed an `expanduser` form, now added, and a path
containing parentheses, because the filter that excludes regular-expression
literals tests the literal's characters rather than how it is used. It also
false-positives on the data string `"/positive"`. The content test is the wrong
test and should be replaced by one on the literal's use.

### Defect 34. `52_deposit_untraced.py` reads a directory the deposit does not contain, and writes zeros over Table 1

Line 53 globbed `cache_pep/*.json`. The deposit contains `cache_pep_assay/` and
`cache_pep_manifest/`. Run from the deposit root the script matched nothing,
exited zero, and overwrote `results/untraced_numbers.json`, which is the sole
source of Table 1, with zeros. Repaired to read the deposited cache through the
deposit root and to stop with a message when it matches nothing.

A reviewer recomputed the four quantities from `cache_pep_assay/` and obtained
76,930 records, 1,145 shorter than eight residues, 76,291 distinct and 1,142
distinct shorter than eight, against the deposited 76,928, 1,145, 76,289 and
1,142. The deposited numbers came from a cache that is not in the deposit, and
the two-record difference is unexplained. Table 1 should be regenerated from the
deposited cache and the four numbers corrected wherever they appear.

### Defect 35. The sequence cap in the mapping audit was undisclosed and the statistic moved with it

`62_epitope_mapping_audit.py` subsamples sequences in `cover_observed` under an
environment variable that appears nowhere in the manuscript, the run log or the
result file. A reviewer measured the consequence: across eight draws at the cap
the panel median modal recovery moved from 0.790 to 1.320 against a reported
1.133, and one antigen's recovery spanned 1.62 null standard deviations. The
project's standing rule is that a result that moves with the random seed is not
a result.

The analysis has been rerun with no cap, which makes the mapping deterministic
given the records. The uncapped medians at width 9 are, in the order modal,
Shannon, relative entropy, Jensen-Shannon, BLOSUM62: consensus mapping over all
records 1.97, 2.02, 1.58, 2.02, 1.48 over 13 antigens; the corrected mapping
1.00, 0.92, 0.10, 0.35, 0.44 over 6. Under the corrected mapping one antigen,
rabies G, exceeds 1.96 under relative entropy at 2.13, Jensen-Shannon at 2.00
and BLOSUM62 at 2.78, so the sentence reporting a single crossing under BLOSUM62
alone was true only at the undisclosed cap.

The circular-shift null is still sampled at 1,000 draws from the L minus 1
distinct shifts, which are few enough to enumerate. A reviewer enumerated them
and found the count of antigens above 1.96 under the modal frequency falls from
7 of 13 to 6 of 13, and that the printed ordering between the modal frequency
and Shannon entropy reverses. The shifts should be enumerated.

### Defect 36. The between-variant comparison is confounded by a change of testable set

Independently computed and deposited at `results/epitope_paired_comparison.json`.
Thirteen antigens are testable under the consensus mapping and six under the
corrected mapping, and the six are a strict subset. The seven that drop out are
the seven highest scoring under the consensus rule, from polio VP1 at 1.88 to
measles haemagglutinin at 3.52, and they drop out because removing the
conservation filter saturates their coverage and leaves too few unsupported
windows to test.

Paired on the six antigens common to both rules, the median change is 0.50 for
the modal frequency, 0.57 for Shannon entropy, 0.30 for relative entropy, 0.41
for Jensen-Shannon divergence, and positive 0.05 for BLOSUM62, which reverses
sign. The consensus median over those same six antigens is 1.44, against 1.97
over all thirteen. Roughly half of the apparent collapse is composition.

The honest statement is therefore narrower and, as two reviewers observed,
stronger: the corrected mapping does not show the recovery to be absent, it
shows that the statistic cannot be computed on the antigens that produced it.
The negative conclusion the paper needs, that the epitope evidence separates no
score, holds either way. The Results section still carries the unpaired framing
and must be rewritten around the paired comparison.

### Defect 37. Figure 6 was the withdrawn analysis

Found independently by all three reviewers. `46_figure6_epitope.py` reads only
`results/epitope_recovery_null.json`, the superseded analysis, and prints its
medians on the figure with a hard-coded "13 antigens from 7 virus families". The
legend had been rewritten to describe four variants; the figure had not been
regenerated, so the submitted document showed the positive result the text
withdraws. One reviewer confirmed by checksum that the image embedded in the
document was byte identical to that figure.

Replaced by `63_figure6_mapping_audit.py`, which draws coverage under both
mapping rules and recovery under all four variants from
`epitope_mapping_audit.json`, and the superseded script is archived. The
regenerated image is now embedded, verified by comparing its SHA-256 against the
image in the rebuilt document.

### Defect 38. The number-tracing script cannot distinguish a traced number from an invented one

Reported in the tenth round by one reviewer and confirmed independently here by
another, which also calibrated it: the script traces 100 per cent of invented
two-, three- and four-decimal numbers in the unit interval and 100 per cent of
invented integers from one to a hundred. It also harvests
`results/manuscript_numbers.json`, a hand-maintained summary, so any value
written there is automatically traced whatever the computed files say. That is
how three stale numbers in the subsample section survived: the text gives 0.422,
0.364 and 0.182 where `matched_subsample_variance.json` gives 0.4278, 0.3725 and
0.1873, and no width is stated.

A reviewer wrote a stricter tracer matching only at the printed precision and
recording every candidate source, and reported that it too traces 100 per cent
of invented one- and two-decimal numbers, with the median matched token having
between 16 and 79 candidate sources. The conclusion is that no set-membership
matcher can establish traceability for this manuscript. The instrument has to be
a declared mapping from each printed number to one named key in one named file,
checked mechanically.

### Still open and recorded

The 0.330 operating rule is set by a single antigen and score combination, moves
to 0.285 if any one of seven combinations is removed, and turns on one
combination whose baseline is 0.7998 against a criterion of 0.8. Its permutation
control cannot fail: a reviewer bounded the probability that any permutation
yields a threshold at or below 0.330 at 8.5 by ten to the power minus seventeen,
and found that 1,930 of 2,000 permutations return no threshold at all while the
test counts those as passes. Nine of the fourteen p-values sit at the resampling
floor and are printed as equalities. Figure 1a displays a cluster bootstrap test
that is not among the declared family of fourteen. The equivalence test is
specified against a smallest effect size of interest that no interval in the
deposit can reach. The Methods describe only the superseded mapping rule. The
power figure is computed for a family of six while the Methods declare fourteen.
The generative AI disclosure sits in the Acknowledgments where the journal now
uses a standalone statement, and omits the tool version. The legacy
`scripts_panel_v3/` directory is undocumented and does not run. The deposit's
stated position on redistributing IEDB records is contradicted by
`data/iedb_measles_raw.json`, which contains them.

## Round 13, 24 December 2026

Thirteenth pass, run against v15 and closing into v16. Nine defects, five of them in quantities
that reached the manuscript.

**39. Two files named panel_background.json ship in the deposit with the same note and different
content.** `results/panel_background.json` aggregates 50,973,967 residues over the 31 included
antigens; `results_exact/panel_background.json` aggregates 8,536,890, a stale product of the
superseded three-antigen stage. Both carried the identical note "aggregate residue composition of
the 31 included antigens", which is false of the second. Frequencies differ by up to 0.026, enough
to move relative entropy and Jensen-Shannon divergence. Class: external record assumed rather than
verified. Found while repairing deposited paths, not by any check that was looking for it. No
reported value is affected, because every script under `scripts/` reads the first file, verified by
grep across the pipeline. Fix: the superseded file's note now states its status and that no script
reads it, and the README names both.

**40. The circular-shift null was sampled when it can be enumerated.** There are only L-1 distinct
shifts, so 1,000 draws added noise for nothing. Enumerated, the consensus-mapped modal-frequency
median moves from 1.97 to 1.95 and the count above 1.96 from 7 of 13 to 6 of 13, and the ordering of
the top three scores changes: Shannon entropy 2.02, Jensen-Shannon divergence 1.98, modal frequency
1.95. Both printed quantities in the Results were therefore set partly by the sampling of the null.
Fixed in `62_epitope_mapping_audit.py`; the null now enumerates, and the legend of Figure 6 says so.

**41. The unpaired epitope contrast was mostly composition.** Reported as a fall from 1.95 to 0.99
under the corrected mapping, it compares 13 antigens against 6. The seven that drop out are the
seven highest-scoring, from measles haemagglutinin at 3.50 to poliovirus VP1 at 1.95. Paired on the
six both rules can test, the consensus median is 1.46, not 1.95, and the fall is 1.46 to 0.99.
BLOSUM62 moves the other way, +0.03. Class: aggregation over unequal groups. The Results section is
rewritten around the paired comparison, and the honest claim is now stated: the corrected mapping
does not show the recovery to be absent, it shows the statistic cannot be computed on the antigens
that produced it.

**42. Nine of fourteen p-values were printed as equalities at the resampling floor.** The raw
cluster-bootstrap p is exactly 0.0001 for nine tests, which is 1/10,000 and the smallest value the
design can return; the Holm-adjusted 0.0014 is 14 times that floor. Reported as values they
overstate precision. Both statements now give them as upper bounds set by the number of resamples.

**43. The permutation control on the 0.330 threshold cannot fail informatively.** Run directly,
1,909 of 2,000 permutations yield no qualifying threshold anywhere on the grid and the remaining 91
sit at 0.985 or above. The sentence claiming that none fell at or below 0.330 is true and carries
almost no information. Rewritten to say what the control does and does not establish.

**44. The 0.330 threshold turns on one combination two ten-thousandths from the cut.** Dengue virus
3 E under modal residue frequency holds a baseline of 0.7998 against a cut of 0.8. At 0.7998 the
qualifying proportion is 0.9545 and the rule stands; at 0.8002 it is 0.962 and the threshold moves.
One further failure among the 132 qualifying combinations would take it to 0.947, below the 0.95
requirement. Now disclosed in the text.

**45. Power was computed at a family of six while the Methods declare fourteen.** Recomputed at
0.05/14, the 80 per cent point moves from 0.63 to 0.67 on the tau-b scale.

**46. Three further manuscript numbers did not match their result files.** The matched-subsample
ranges were 0.422, 0.364 and 0.182 against computed values of 0.4278, 0.3725 and 0.1873, and no
width was stated although the quantity differs at width 15. The claim that no antigen falls below
0.937 in distinct score fraction under relative entropy is false: rubella virus E1 is at 0.9366. The
abstract gave within-score reproducibility as 0.99 and the discussion as 0.98 for what reads as the
same quantity; 0.99 is relative entropy alone and 0.98 is the median over the three resolving
scores, and the abstract now says which.

**47. Deposited IEDB record counts were row counts, not records.** 56 structure identifiers appear
in more than one organism pool, so 76,930 rows give 76,874 distinct records. The Methods claimed
deduplication by structure identifier while the ledger counted rows. `52_deposit_untraced.py` now
records both, and the Methods state both. No manuscript table carried these numbers: Table 1 is the
exclusion ledger, and its eight rows and criteria were verified against the deposited ledger.

**Checked and found clean this round.** Table 1 against the deposited inclusion ledger, eight rows
and four fields each, with 39 targets less 8 excluded giving the 31 retained. Citation integrity
after the rewrite: 43 citation tokens, 28 distinct works, every listed reference cited, no
duplicate DOI, maximum reference cited equal to the list length. Figure 6 regenerated from the
enumerated null and confirmed embedded by hash. Dash policy: zero em and en dashes in the built
document.

**Self-correction.** Two checks in this round were written badly and caught before they were
reported. A regression comparison of `35_multiscore.py` compared the result file against itself
because the script exited on a missing argument, and would have reported 1,550 fields in agreement
had it not been inspected. A path scan reported zero unresolvable references across 106 files only
because the scanner had begun flagging its own corrected form; the honest figure is 20, all of them
in the archival `scripts_panel_v3/`, and none under `scripts/`, `R/` or `manuscript/`.

## Round 14, 24 December 2026

Prompted by reading the full text of reference 21, rather than its record, after the senior author
supplied the published version.

**48. The Methods overstated the stability guarantee of reference 21.** The sentence relating the
score-equivalence tier to the inflated top-k operator made three errors. It attached the
at-least-k property to boundary ambiguity, when that operator returns at least k items for every
score vector and more than k only when the boundary is ambiguous. It called the tier "the same
object with the tolerance set to zero", when at zero tolerance the paper's inflated top-k and its
fixed-margin comparator coincide, so the limit identifies a set and not one of the two operators;
the paper shows the inclusion between them can be strict for three or more items. Most seriously,
it placed the assumption-free guarantee next to the identification, which invites the reader to
carry that guarantee to the tier. The guarantee pairs the inflation tolerance with the tolerance at
which the scoring algorithm is itself stable, so at zero tolerance it requires scores invariant to
removing one observation. Tested on the first panel antigen, removing a single sequence moves the
score vector by up to 0.0050 in Euclidean norm across 40 leave-one-out probes, because every
per-position modal count can change. The matched tolerance is therefore strictly positive and the
tier carries no guarantee from that theorem. Class: claim outruns its evidence, in a passage about
another group's result. Fixed: the Methods now state the at-least-k property unconditionally, call
the tier a zero-tolerance limit, give both qualifications, and describe the tier as a tie-invariant
set-valued summary rather than an operator carrying the guarantee. The 0.0050 figure is a probe and
is deliberately not quoted in the manuscript, which makes the qualitative point instead.

**49. The Discussion claim about that paper was true but weaker than the source supports.** It
asserted that the authors set exact ties aside because instability under frequent ties depends on
the tie-breaking rule. The published paper states the mechanism directly in a footnote to its
Netflix experiment: a shrinkage term was added to the scores because without it many items tied
near the top, and characterising top-k instability under frequent ties is heavily dependent on the
choice of tie-breaking rule. The sentence now reports the mechanism and adds that the ties in this
panel are not removable by the same device.

**Checked and found clean.** Reference 21 verified against the arXiv record: title, all four
authors and identifier 2506.02257 match, and the DOI 10.48550/arXiv.2506.02257 is correct for the
paper. The DOI resolves to the preprint rather than the journal version because Transactions on
Machine Learning Research mints none; the entry carries both the DOI and the OpenReview locator,
which is the closest available to the published article.

## Round 15, 24 December 2026

Prompted by the senior author attaching an earlier build and asking whether the current version is
better. Comparing the two found one defect in the earlier text and one omission in the current one.

**50. The chance-match control carried a wrong probability, and its exposure differs by four orders
of magnitude between the two mapping rules.** The earlier build stated that an exact eight-residue
match arises by chance in a sequence of this length with probability near 2 by 10 to the power -8.
Under a uniform twenty-letter alphabet the value is 4.9 by 10 to the power -8 for a 1,269-residue
sequence, and under the panel's own residue composition, whose per-site identity is 0.0593 rather
than 0.05, it is 1.9 by 10 to the power -7. The stated figure matches neither and appears to be the
composition-aware value with the exponent mistyped. The sentence did not survive into the current
version, so no corrected number was owed, but checking it exposed a substantive point. The control
was computed for consensus mapping, which searches one reference of a few hundred residues. The
corrected mapping accepts a peptide occurring anywhere in any observed sequence, so the number of
sites searched grows with the depth of the set. Across the 29 included antigens with sequence files,
the chance-match probability for an eight-residue peptide is 3.4 by 10 to the power -8 to 1.9 by 10
to the power -7 under consensus mapping and 1.0 by 10 to the power -5 to 1.7 by 10 to the power -3
under observed mapping, the maximum being respiratory syncytial virus F with 20,000 retrieved
sequences. Chance matches are one-sided, adding coverage rather than removing it, so they push the
corrected mapping toward the saturation the Results report, and the exposure is confined to the
shortest accepted peptides because the probability falls by a factor of 0.0593 per additional
residue. Class: database bias, and a control evaluated under one condition then relied on under
another. Added to the Methods with the verified values, computed in the new 64_chance_match.py and
deposited as results/chance_match_by_mapping.json.

**Self-correction.** The first draft of that Methods passage attributed the computation to
61_iedb_retrieve_with_assay.py, which does not perform it, and the values had been produced in an
ad-hoc cell rather than deposited code. Both were corrected before the version was rebuilt: the
computation is now a deposited script and the attribution names it.

**Identification of the attached build.** It is not v11. By its contents it predates v13: the
article type is Article rather than Original Research, the title is the superseded one without
"audit", citations are in square brackets rather than the Frontiers parenthetical form, the
declarations carry "Competing interests" with no CRediT author contributions and no data
availability placeholder, the author affiliation markers differ from the final list, and the
embedded Figure 6 is the withdrawn epitope analysis. It does carry the TecNM grant number, which
entered at v12, so it is a v9 or v10 state with the funding line added rather than any version in
this sequence.

## Round 16, 24 December 2026

Requested expansion of the measles content, the manuscript being the first output of TecNM grant
26554.26-P. Two findings, both additions rather than corrections.

**51. The strongest measles-specific result in the dataset was not reported.** The measles Results
section reported degeneracy and reproducibility under the modal residue frequency but not agreement
between scores, which for these antigens is lower than the panel median. Across the ten pairs of
scores at width 9 the median overlap of the ordered shortlist is 0.046 for haemagglutinin and 0.080
for fusion protein, against a panel median of 0.105; haemagglutinin ranks sixth lowest of the 31
antigens. Four of the ten pairs select score-equivalence tiers for haemagglutinin that share no
window, rising to six of ten at width 15. The weakest pair in both antigens is Shannon entropy
against BLOSUM62, at 0.008 and 0.011, and the strongest is modal residue frequency against Shannon
entropy, at 0.888 and 0.735, which follows from both being computed from residue counts alone. The
section now reports these, together with the practical consequence: under relative entropy both
antigens resolve above 0.97 with reproducibility above 0.98 and clear the resolution condition at
either width, while under the modal residue frequency fusion protein resolves 0.269, fails that
condition, and yields a top 20 drawn from 25 windows the score cannot separate. The derived
quantities are computed in the new 65_measles_summary.py and deposited as
results/measles_summary.json, because the medians, panel rank and disjoint-pair counts are not
themselves stored in between_score_agreement.json.

**52. The abstract and title named no antigen.** Measles appeared 23 times in the body, including a
dedicated Results section, but nowhere in the title or abstract, so the worked pair was invisible to
anyone reading the record alone and to keyword retrieval. The title now names measles haemagglutinin
and fusion protein while keeping the result statement first, at 138 characters, and the abstract
gives the sequence counts and the two measles figures above. The phrase "31 viral vaccine targets"
was separately corrected to "31 viral antigens" after checking the panel: CMV glycoprotein B has no
licensed human vaccine, Moderna's mRNA-1647 having missed its phase 3 endpoint, and human West Nile
candidates have not passed phase 2, so two of the 31 are not targets of any licensed vaccine.

**Checked and found clean.** The scope paragraph is unchanged and still states that the work
identifies no vaccine candidate, that nothing indicates any peptide is immunogenic, protective or
safe, that licensed measles vaccines remain the established intervention, and that measles
resurgence in the Americas reflects coverage gaps rather than vaccine failure. Zero em or en dashes
in the built document. Every measles figure added was reproduced from the deposited result files
before it was written.

## Round 17, 24 December 2026. Single-run reproduction

The senior author required that every result in the repository come from one run performed today.
The pipeline had never had a documented entry point, so this round built one, `RUN_ALL.sh`, and
executed it against the deposited inputs. The run exposed nine defects, five of which stopped it
outright. None changed a reported value: after the ninth repair, today's run reproduced the previous
deposit in 18,910 of 18,913 fields across 31 result files, and the three remaining fields were absent
rather than different, for the reason given at 59 below.

**53. The curated measles intermediate was not in the deposit.** Twenty scripts read
`seqs_H.txt` and `seqs_F.txt`, the length-filtered measles records. Neither was deposited, so a
fresh run could not locate the two antigens the title now names. The curation itself is
reproducible, because the GenPept records ship with the deposit: rerunning `02_curate.py` gives
4,185 H and 3,066 F records, byte-identical to the files the original analysis used, with 4,290 and
3,180 retrieved and 105 and 114 dropped for non-standard residues. `RUN_ALL.sh` now runs the
curation as its first analysis step. The scanner missed this because the path is built from a
variable rather than written as a literal.

**54. Two conventions for where the curated files live.** Seven scripts hard-code
`results/seqs_H.txt`; fourteen take the directory as an argument. The run died at
`27_audit_class_tests.py` on the mismatch. Standardised on `results/`.

**55. Two blind spots in the deposit path scanner, which is this project's own tool.** It checked
absolute paths and `os.listdir` directories but never a quoted relative path, which is how
`data/VZV_gE.fasta` and `data/Rubella_E1.fasta` survived ten repair rounds and three reported counts
of zero in `38_multiscore_audit.py` (defect 61 below). Widened, it also had to learn that a path some
script writes is produced by the run rather than missing from it, or it flags every intermediate
whenever it runs before the pipeline.

**56. A dead dependency forced broken scripts into the run.** `62_epitope_mapping_audit.py` loaded
`results/epitope_recovery_null.json` and never read it, so the superseded `43` and `44` had to run to
produce a file nothing used. Both fail against the deposit, reporting zero coverage for all 31
antigens. The manuscript reports no value from `43`, `44` or `54` and names none of their outputs, so
they are retained for provenance and excluded from the run, and the dead load is removed.

**57. An empty directory shipped in the deposit.** `45_epitope_audit.py` iterates
`cache_pep_manifest/`, which ships with zero files, so its peptide-filtering audit divided by zero.
Repointed to `cache_pep_assay/` and adapted to its record shape, it passes and independently
confirms the Methods: 76,930 retrieved rows across 20 organism pools, 76,874 distinct records, 1,145
shorter than eight residues, none with a non-standard residue.

**58. The truncated helper load, again.** `55_seed_resume_check.py` executes the first 150 lines of
`35_multiscore.py` to obtain its helpers. The slice included the definition of `boot_counts` but not
its return statement, so the function returned None. This is the same defect as 22, fixed in
`50_bootstrap_mcse.py` and left in place here. Repaired the same way, by splitting on the panel
driver line; the check then passes with 1,160 fields compared and none differing.

**59. Three numbers in the threshold sentence traced to no code.** The earlier
`operating_threshold.json` carried `n_at_or_above_rule1` (132),
`proportion_meeting_high_baseline_at_threshold` (0.9545) and `proportion_one_grid_step_below`
(0.9474), which are the manuscript's "132 of the 155", "0.955" and "0.947". No deposited script
emitted them; they had been written into the result file outside the pipeline. The computation is
now in `47_operating_threshold.py` and reproduces all three exactly.

**60. The paired epitope comparison was computed outside the pipeline.** The values in the epitope
Results section came from an interactive calculation. They are now produced by
`66_epitope_paired_comparison.py` and reproduce exactly: consensus medians over the six common
antigens of 1.46, 1.49, 0.73, 1.26 and 0.50, observed medians of 0.99, 0.94, 0.11, 0.35 and 0.43, a
paired change of +0.03 for BLOSUM62 against negative values for the other four, and measles
haemagglutinin highest among the dropped at 3.50 with poliovirus VP1 lowest at 1.95.

**61. Hard-coded panel paths.** `38_multiscore_audit.py` named `data/VZV_gE.fasta` and
`data/Rubella_E1.fasta` for antigens that live in `data/panel/` as gzipped files. Repaired.

**Verification of the run.** Every headline value recomputed from today's results: 31 included
antigens; distinct-score-fraction medians at width 9 of 0.36 under the modal frequency and 0.99
under relative entropy; within-score reproducibility of 0.981 over the three resolving scores;
relative-entropy minimum 0.9366 for rubella E1; 14 of 31 antigens failing the 0.330 condition under
the modal frequency; panel median between-score agreement 0.105; measles haemagglutinin median
0.046 with four of ten score pairs disjoint, sixth lowest of 31. All six figures the manuscript
embeds were regenerated today. The run log is deposited as `run_today.log`, 46 steps.

**Open, and stated rather than repaired.** `results/score_grid_saturation.json`, which
`32_figure4_samplesize.py` reads for Figure 4, is produced by no deposited script. It was carried
forward from the previous deposit rather than regenerated, so Figure 4 rests on a file whose
generating code is absent. The retrieval steps that contact GenBank and IEDB were not re-run, since
a fresh retrieval would return a different record set and move every downstream value; the retrieved
inputs ship with the deposit and their checksums are in the manifest. The R cross-language
verification logs in `results/` are dated artifacts of earlier sessions and were not regenerated
today, so the cross-language agreement reported in the manuscript rests on those earlier runs.

## Round 18, 24 December 2026. R verification against today's results

The base R suite had never been run against the results produced by the single documented run, and
its deposited logs predated the nine repairs of round 17. It was executed here in full. Every check
passes, and the deposited logs are replaced with today's.

`verify_panel.R`, the integer-reformulation check of the single-score pipeline: 566 deterministic
comparisons, 0 disagreements, which is the figure the Discussion reports. It confirms the curated
measles inputs independently, at n=4,185 and L=617 for haemagglutinin and n=3,066 and L=550 for
fusion protein.

`verify_multiscore.R`, the five-score check: the deposited BLOSUM62 submatrix agrees with 9 of 9
known entries and is symmetric, and 2,232 deterministic fields agree with no disagreements.

`verify_new_analyses.R`: 6 of 6 checks pass, including that distinct scores give a correlation of 1,
that a uniform background reproduces the entropy ordering, that changing the background moves the
selected tier, and that the threshold falls as persistence rises, at 0.550, 0.330 and 0.250.

`crosscheck_bootstrap.R` at 400 resamples on the four reference antigens: all 8 tier-Jaccard
comparisons agree within Monte Carlo error, the largest difference being 0.0108 against a combined
standard error of about 0.009.

`verify_multiscore.R` at 400 resamples: 40 rank-biased-overlap comparisons, 36 within two combined
Monte Carlo standard errors and a largest absolute difference of 0.0130. The four that exceed the
threshold differ by 0.0001 to 0.0010, below the third decimal the manuscript reports, and arise
where the Monte Carlo error is itself near zero so the ratio is unstable; about two exceedances are
expected by chance in 40 comparisons at this threshold.

**62. The R suite had no documented entry point either.** Added as `RUN_R.sh`, with the deterministic
checks by default and the bootstrap behind a `BOOT` variable, every log dated so a later run cannot
overwrite an earlier one.

**63. A misleading usage line in `verify_panel.R`.** It asked for `full_panel.json`, which omits
`score_denominator` and `n_distinct_scores`; the script fails on that file with a type error rather
than a clear message. It requires `panel_exact.json`. The usage line now says so. This cost a cycle
today and would have cost one to any reader.

## Round 19, 25 December 2026. Cross-platform R verification, and the chance-match estimand

The R suite was run a second time on macOS under R 4.6.1, against the results of the single
documented run. `verify_multiscore.R`: 2,232 fields compared, 0 disagreements. `verify_panel.R`:
566 deterministic comparisons across the 31 antigens, 0 disagreements. `verify_new_analyses.R`:
6 of 6. The counts match the Linux run under R 4.3.3 exactly, so every deterministic quantity in
the manuscript now holds across two operating systems, two R builds and two BLAS implementations.
Reading the per-antigen table of that run against the deposit exposed the following.

**64. The chance-match control was computed on the retrieved set, not the set the mapping
searches.** `64_chance_match.py` counted every record in `data/panel/*.fasta.gz`. The pipeline
searches the curated set: `35_multiscore.py` keeps a sequence only where its length equals the
reference length and it contains none but the twenty standard residues. Five antigens differ:
DENV2 E 5,497 against 5,463, influenza A H3 haemagglutinin 20,000 against 19,215, mumps HN 140
against 138, respiratory syncytial virus F 20,000 against 18,459, rubella E1 143 against 141.
Two antigens standing at exactly 20,000 is the retrieval cap, not a count, and that was the tell.

The arithmetic was right and the estimand was wrong. Repaired, the observed-sequence range moves
from 1.039 by 10 to the power -5 through 1.738 by 10 to the power -3, down to 1.024 by 10 to the
power -5 through 1.646 by 10 to the power -3, and the maximum changes identity from respiratory
syncytial virus F to influenza A H3 haemagglutinin. Tied at the cap, respiratory syncytial virus F
led on protein length, 574 residues against 566; curation removes 1,541 of its records against 785
for H3, and the ordering reverses. The consensus-mapping range is unchanged at 3.356 by 10 to the
power -8 through 1.934 by 10 to the power -7, since it depends on the reference length alone. The
conclusion stands: the two mapping rules differ by four orders of magnitude.

The manuscript reported the superseded bound and named the wrong antigen as the maximum. Both are
corrected, and the sentence now says which set is searched. The repaired script raises if its
curated count disagrees with `multiscore.json`, so the two can no longer drift apart in silence.
The recomputation was confirmed by an independent implementation that replicates the curation rule
and reproduces the deposited sequence count for all 29 antigens before any value is compared.

**65. A field named for the mode held the maximum.** The same script wrote `modal_length` while
computing `max`. On this panel the maximum equals the mode for all 29 included antigens, so no
reported value was wrong, but on a panel where they diverge it would have emitted a false modal
length without failing. The field is now `reference_length`, which is what the curation rule uses,
and `n_sequences` is now `n_curated_sequences`. The related construction in `35_multiscore.py`,
which takes the first record's length as the reference, is recorded and not repaired: changing it
would move every deposited number, and the first record's length is in fact the modal length for
all 37 panel files and for both measles files.

A false alarm of ours, recorded because it nearly reached this register as a finding. Measuring
`seqs_H.txt` and `seqs_F.txt` by raw line length gave modal lengths of 631 and 564 against the 617
and 550 the manuscript reports, a gap of exactly 14 in both. The files are TSV, read as such at
line 156 of `35_multiscore.py`, and 14 is the width of the accession, the genotype and their two
tabs. Parsed correctly, every one of the 4,185 haemagglutinin sequences is 617 residues and every
one of the 3,066 fusion sequences is 550. No defect.

**Consequence for the deposit.** Version 1.0.0, archived under 10.5281/zenodo.25638694, carries the
superseded result file. A manuscript whose argument is that every number traces to a deposited file
cannot cite an archive that contradicts it, so v1.0.1 is required and the data availability
statement cites the version DOI of v1.0.1 rather than that of v1.0.0.

**66. The supplement relation in `.zenodo.json` was pinned to a tag and went stale on the first
bump.** The file carried `isSupplementTo https://github.com/AlexCaFu/antigen-selection-reproducibility/tree/v1.0.0`
as a literal value. The v1.0.1 release therefore archived the correct tree, 19b3600, while telling
DataCite it supplemented the v1.0.0 tree. The archived files and the version metadata were right;
only the cross-reference was wrong. Caught by reading the minted record against DataCite rather
than trusting the release. The field now names the repository rather than a tag, so it cannot go
stale again, and the version-specific binding is carried by the Zenodo version DOI itself, which is
what the manuscript cites. The published v1.0.1 record needs the same correction applied by hand,
which Zenodo permits as a metadata edit without affecting the DOI.

**67. The last untraced result file now has a generator, and it reproduces the file byte for
byte.** `results/score_grid_saturation.json`, which Figure 4 reads, was carried forward from an
earlier session with no deposited script that writes it. Open since round 17 and flagged in every
report since. `67_score_grid_saturation.py` now recomputes every field from the curated sequences
and from deposited result files. Its output is byte-identical to the carried-forward file: 217
fields compared, 0 differ, and the same sha256.

Two field definitions had to be recovered rather than read, and both were confirmed against all 31
antigens before anything was written. `grid_values` is the number of values the integer window score
can take, which is w times the quantity n minus the ceiling of n over 20, plus one: each position's
modal count is at most n and at least the ceiling of n over 20, because twenty residues cannot cover
n sequences without one occurring that often, and a window score sums w such counts. `attainable` is
the smaller of that grid and the window count, which is the binding constraint on how many distinct
values can be observed. `observed_distinct` was not back-derived from the saturation figure; it is
computed from the sequences as the number of distinct integer window sums, and it reproduces the
carried value for every antigen.

The script fails rather than writes on three conditions: fewer than 31 antigens assembled, a
disagreement with the carried-forward file, or a disagreement with the distinct-score fraction that
`29_rbo_selfbaseline.py` reports independently. It also fails if the attainable grid ever stops
exceeding the window count, which is the claim Figure 4 annotates. On this panel the grid exceeds
the window count by 2.1 to 294.4 fold, so ties are not forced by the coarseness of the score. The
step is now in `RUN_ALL.sh` after 65 and before the figure block, since Figure 4 reads its output
and it needs `rbo_self_baseline.json` from step 29.

The figures were not regenerated. The input file is byte-identical, so Figure 4 is unchanged from
the documented run, and rerendering it would alter only its embedded timestamp.

With this closed, no number in the manuscript traces to a result file without a deposited script
that produces it.

**66, continued.** The hand-added entry was removed rather than repointed. Zenodo's GitHub
integration already records the repository in its own `code:codeRepository` field, which the record
displays under Software, so the entry in `.zenodo.json` duplicated a link Zenodo supplies and added
only a tag that could go stale. Verified on the edit form for record 25640445: the repository URL is
held independently of the related-works list, so removing the latter loses nothing. The published
v1.0.1 record was corrected the same way, as a metadata edit, which does not move the DOI.
