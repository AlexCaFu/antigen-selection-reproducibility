module.exports = {
 "title": "Score choice dominates conservation-based antigen selection: measles haemagglutinin and fusion protein within a panel of 31 viral antigens",
 "articleType": "Original Research",
 "runningTitle": "Running title: Score choice dominates conservation-based antigen selection",
 "authors": [
  [
   "María Magdalena Serrano-Ortega",
   "1,†"
  ],
  [
   "María Teresa Hernández-Huerta",
   "2,3,†"
  ],
  [
   "Luz del Rosario Fuentes-Ríos",
   "3"
  ],
  [
   "Nahui Samanta Nájera-Segura",
   "1,4"
  ],
  [
   "Efrén Emmanuel Jarquín González",
   "5"
  ],
  [
   "Eduardo Pérez-Campos",
   "6"
  ],
  [
   "Sonia Moreno-Cabral",
   "1"
  ],
  [
   "Gilberto Castañeda-Hernández",
   "7"
  ],
  [
   "Héctor A. Cabrera-Fuentes",
   "1"
  ]
 ],
 "affiliations": [
  "1 División de Estudios de Posgrado e Investigación, Tecnológico Nacional de México, Instituto Tecnológico de Tijuana, Baja California, Mexico.",
  "2 SECIHTI, Facultad de Medicina y Cirugía, Universidad Autónoma Benito Juárez de Oaxaca, Oaxaca 68020, Mexico.",
  "3 Centro de Investigación Facultad de Medicina UNAM-UABJO, Facultad de Medicina y Cirugía, Universidad Autónoma Benito Juárez de Oaxaca, Oaxaca 68020, Mexico.",
  "4 Unidad Coronaria y Urgencias Cardiovasculares, Instituto Nacional de Cardiología Ignacio Chávez, Mexico City, Mexico.",
  "5 Dirección General de los Servicios de Salud de Oaxaca, Secretaria de Salud, Servicios de Salud de Oaxaca, Oaxaca, Mexico.",
  "6 División de Estudios de Posgrado e Investigación, Tecnológico Nacional de México / Instituto Tecnológico de Oaxaca, Oaxaca, Mexico.",
  "7 Departamento de Farmacología, Centro de Investigación y de Estudios Avanzados del Instituto Politécnico Nacional, Mexico City, Mexico.",
  "† These authors have contributed equally to this work and share first authorship.",
  "ORCID: María Magdalena Serrano-Ortega 0000-0003-4007-2386; María Teresa Hernández-Huerta 0000-0003-2182-2540; Nahui Samanta Nájera-Segura 0009-0009-1802-7846; Efrén Emmanuel Jarquín González 0009-0009-4203-5555; Eduardo Pérez-Campos 0000-0001-6720-7952; Sonia Moreno-Cabral 0009-0002-9324-3791; Gilberto Castañeda-Hernández 0000-0001-9149-885X; Héctor A. Cabrera-Fuentes 0000-0002-8502-7098.",
  "Correspondence: hector.cabrera@tectijuana.edu.mx."
 ],
 "abstract": "Computational antigen selection ranks windows of a viral protein by sequence conservation and carries the top-scoring windows forward. We analysed 31 viral antigens and 95,155 sequences under five conservation scores, with tie-aware metrics and exact comparisons, taking measles virus haemagglutinin and fusion protein as a worked pair at 4,185 and 3,066 sequences. Irreproducibility of the ordered shortlist separates into a degeneracy term and a sampling term, and degeneracy is predicted by how finely a score resolves windows under every score tested. Degeneracy is largely a property of the scoring function: modal residue frequency resolves a median 0.36 of windows, relative entropy 0.99. Resolving ties raises reproducibility under resampling to a median of 0.98 across the three scores that resolve, without producing agreement. Median agreement between scores on identical data is 0.17, 47 of 310 comparisons select disjoint shortlists, and within-score reproducibility exceeds between-score agreement for all 31 antigens. For measles haemagglutinin the median agreement between score pairs is 0.046 and 4 of 10 pairs select tiers sharing no window; under the modal residue frequency measles fusion protein resolves 0.269 of its windows with 25 tied at the best score, against 0.972 under relative entropy. Ordered shortlists held four fifths of their top-weighted content under tie-breaking alone only above a distinct score fraction of 0.33, which 14 of 31 antigens fail under modal residue frequency and none under relative entropy. Against a block-structure null, apparent recovery of curated epitope regions is not robust to how peptides are mapped: it disappears when the mapping is not itself conditioned on conservation, so that evidence does not select among the scores. This study concerns selection procedures and reports no vaccine candidate.",
 "keywords": "Keywords: antigen prioritization, immunoinformatics, sequence conservation, ranking stability, score ties, rank-biased overlap, reproducibility, measles virus",
 "sections": [
  {
   "h": "Introduction",
   "p": [
    "Choosing which part of a pathogen protein to carry into a candidate immunogen is, in most computational pipelines, a ranking problem. A window is passed along the protein, each position receives a conservation score computed from a set of sequences, the window scores are sorted, and the highest are taken forward. The ranked list is then reported as a result, usually as a table of coordinates and scores.",
    "Two questions about that list are rarely asked. The first is whether it would look the same if the analysis were repeated on a different sample of sequences. The second, which turns out to matter more, is whether it would look the same under a different conservation score. Both questions are complicated by ties. Conservation scores over windows take a limited number of distinct values, and where several windows carry the same score their relative order in the output is produced by the sorting routine rather than by the data, so any quantity computed from rank position inherits that arbitrariness.",
    "The effect of ties on ranked output is established in information retrieval, where score ties between documents have been shown to affect the repeatability of results (1), and where a recent analysis attributes apparent progress in one recommendation task to the tie-breaking rule rather than to the methods (2), and where order invariance has been proposed as a component of the evaluation protocol for tie-heavy scores (3). The statistical treatment of ties in rank correlation dates to Kendall (4), and tie-aware formulations of top-weighted agreement have been developed for rank-biased overlap (5,6) and for weighted correlation indices (7). These results have not been brought to antigen prioritization, where the ranked list is the product.",
    "Conservation itself is not one quantity. The simplest measure is the frequency of the most common residue at a position. Shannon entropy uses the whole residue distribution (8). Relative entropy against a background composition is the quantity plotted as information content in a sequence logo (9). Jensen-Shannon divergence against a background was shown by Capra and Singh to identify functionally important residues better than Shannon entropy (10). A substitution matrix such as BLOSUM62 scores chemical similarity rather than identity (11). All five are described as conservation measures and all five are used to rank candidate regions.",
    "Conservation scores have been compared before. Johansson and Toh applied 25 conservation and variation scores to 455 catalytic-site alignments and clustered them by Spearman correlation into a substitution-matrix group and a residue-frequency group (12). That comparison measured agreement with a rank correlation, which on tied data is not a function of the scores alone, and it did not report how many distinct values a score takes. Evolutionary conservation remains one of the standard criteria in current antigen-selection guidance (13), and conserved-window selection of this kind is applied in published pipelines for immunogen design, including sequence and structure-guided selection of conserved peptides from SARS-related coronaviruses (14).",
    "We measured how far conservation-based antigen rankings replicate, what governs the answer, and how far the answer depends on which of these scores is used. The analysis covers 31 viral surface and structural antigens spanning three orders of magnitude in available sequence depth, and includes measles virus haemagglutinin and fusion protein as a worked pair. Agreement is measured only with metrics defined in the presence of ties. Score comparisons are exact, either in integer arithmetic or through a canonicalization whose tolerance is justified against the precision of the data. The contribution of ties is separated from the contribution of sampling rather than confounded in a single figure."
   ]
  },
  {
   "h": "Results",
   "p": []
  },
  {
   "h": "A panel spanning three orders of magnitude in sequence depth",
   "p": [
    "Protein sequences were retrieved for 39 viral antigen targets and filtered to the modal length with only the twenty standard residues. Eight targets were excluded before analysis by a rule fixed in advance, requiring a modal length of at least 200 residues and at least 100 sequences; the excluded targets and the reason for each are in Table 1.",
    "The analysed panel comprises 31 antigens and 95,155 sequences. Sample size ranges from 138 sequences for mumps virus haemagglutinin-neuraminidase to 19,215 for influenza A H3 haemagglutinin, a span of 139-fold. Protein length ranges from 226 to 1,269 residues. Every quantity was computed under five conservation scores at two window widths, 9 and 15 residues, chosen in advance to match the typical lengths of class I and class II peptide ligands. The five scores are defined in Table 2.",
    "Measles virus haemagglutinin and fusion protein enter the panel with 4,185 and 3,066 sequences at modal lengths of 617 and 550 residues. Measles nucleoprotein was excluded, its dominant database record having a modal length of 150 residues."
   ]
  },
  {
   "h": "Comparisons are exact rather than tolerant",
   "p": [
    "Two of the five scores are integer valued. The modal frequency over a window is an integer sum of modal counts divided by the window width times the sample size, and the BLOSUM62 sum over all pairs of sequences at a position is an integer because the matrix is integer valued. For these, ties, the count of distinct scores and tier membership are settled by comparing integers, with no tolerance.",
    "The other three are sums of logarithms and cannot be compared exactly in floating point. These are canonicalized: window values are sorted, grouped by single linkage at a tolerance of 1e-12, and each window takes its group index, so every downstream comparison operates on integers. The tolerance is justified rather than assumed. A window value is a mean of at most 15 per-position terms each below 4.33, so in float64 with machine epsilon of 2.2e-16 the accumulated error is bounded near 1e-14, two orders below the tolerance, while any score difference that is not an artifact is many orders above it. A structural check confirms the grouping: windows whose multisets of per-position residue counts are identical must be exactly equal, and every such pair fell in the same group for all nine antigen and score combinations tested.",
    "That check also shows why the scores differ. For relative entropy and Jensen-Shannon divergence the number of tied window pairs equalled the number forced by identical count multisets exactly, 16 for measles fusion protein and 32 for varicella-zoster virus glycoprotein E at width 9. For Shannon entropy the tolerance found 1,979 and 123,382 tied pairs against those same structural counts. Shannon entropy is symmetric in the residue counts, so positions of different composition but equal entropy collapse together; a score measured against a background composition does not collapse them.",
    "The necessity of exact comparison was established rather than assumed. An earlier version of this analysis counted distinct scores from floating-point values rounded to twelve decimals, and an independent reimplementation in a second language disagreed on 15 of 62 values by 0.002 to 0.003, with neither implementation consistently the more accurate. After the integer reformulation the two implementations agree on 566 of 566 deterministic comparisons. Bootstrap quantities draw from different generators, and a single run of either implementation does not establish that they agree. Across eight independent Python runs of 4,000 replicates the bootstrap mean for measles fusion protein at width 15 is 0.4624 with a standard error of 0.0006, and three independent R runs give 0.4618, 0.4634 and 0.4636, so the two implementations estimate the same quantity and the residual differences between single runs are Monte Carlo error."
   ]
  },
  {
   "h": "Score degeneracy is largely a property of the scoring function",
   "p": [
    "The fraction of windows carrying a distinct score has a median across the panel of 0.361 for the modal frequency and 0.855 for Shannon entropy, against 0.987 for relative entropy, 0.987 for Jensen-Shannon divergence and 0.965 for BLOSUM62, at width 9. The spread within a score is as striking as the difference between them: under the modal frequency the fraction falls to 0.013 for varicella-zoster virus glycoprotein E, where 491 of 615 windows share the single best score and the protein yields 8 distinct window scores in total, while under relative entropy no antigen in the panel falls below 0.936, the minimum being 0.9366 for rubella virus E1. Figure 2a shows the distributions.",
    "The number of attainable score values exceeds the number of windows for all 31 antigens at the sample sizes available, so these ties are not forced by the coarseness of the score and reflect invariance across the observed sequence diversity, resolved or not resolved according to how much of the residue distribution the score uses."
   ]
  },
  {
   "h": "Irreproducibility separates into a degeneracy term and a sampling term under every score",
   "p": [
    "Agreement between two ranked lists was measured with rank-biased overlap (15), taken in expectation over independent uniform tie-breaking rather than from one arbitrary break, at persistence 0.95.",
    "Applying this to one score vector against itself gives the expected agreement between two independent tie-breaks of the same data, with no resampling. That isolates what degeneracy alone costs the ordered list. Subtracting the bootstrap value from it gives what sampling costs. The two sum to the total loss of agreement.",
    "Score resolution predicts the degeneracy term under all five scores. Kendall tau-b at width 9 is -0.766 for the modal frequency, -0.846 for Shannon entropy, -0.615 for relative entropy, -0.617 for Jensen-Shannon divergence and -0.783 for BLOSUM62, with cluster bootstrap intervals excluding zero in every case and Holm-adjusted p of 0.0112 for the weakest across the family of fourteen multiscore tests. Nine of those fourteen raw p-values, the strongest among them, are exactly 0.0001, the smallest value 10,000 cluster resamples can return, so for those tests the Holm-adjusted value of 0.0014 is an upper bound set by the number of resamples and not an estimate of the p-value. The corresponding values at width 15 are -0.815, -0.818, -0.350, -0.340 and -0.702. The mechanism is therefore general to the scoring approach rather than particular to one statistic, which the previous version of this analysis could not establish. Figure 1a shows each term against score resolution, Figure 1b the unordered tier against the ordered list, and Figure 1c the decomposition at width 9.",
    "The construction was verified three ways before use: against the closed form when every score is tied, against a Monte Carlo over 200,000 random tie-breaks of a worked example agreeing to 8.4 by 10 to the power -5, and by hand for varicella-zoster virus glycoprotein E at width 9, where 491 windows share the best score and the expected examination depth is 20, so the baseline should approximate 20 divided by 491, or 0.0407. The computed value is 0.0407."
   ]
  },
  {
   "h": "Resolving ties buys reproducibility without buying agreement",
   "p": [
    "Scores that resolve are reproducible under resampling. The median rank-biased overlap between a ranking and its bootstrap replicates at width 9 is 0.988 for relative entropy, 0.981 for BLOSUM62 and 0.965 for Jensen-Shannon divergence, against 0.566 for the modal frequency and 0.558 for Shannon entropy. Figure 2b shows the distributions. On the usual reading, three of the five scores produce highly reproducible shortlists.",
    "They do not produce the same shortlists. Across 310 antigen and score-pair comparisons on identical data, with no resampling involved, the median agreement between two scores is 0.166, with a tenth percentile of 0.027. For 47 of the 310 comparisons the two scores select completely disjoint tiers, sharing not one window of twenty. Figure 2c gives the median agreement for every pair of scores against the within-score reproducibility on the diagonal.",
    "The comparison is systematic rather than driven by particular antigens. Taking for each antigen the median within-score reproducibility and the median between-score agreement, the first exceeds the second for all 31 antigens, by a median of 0.836 at width 9 with a cluster bootstrap interval of 0.791 to 0.860 and a Holm-adjusted p of at most 0.0014, again at the resampling floor, and by 0.826 at width 15. Figure 2d shows every antigen below the diagonal. The largest gaps are for mumps virus fusion protein, where within-score reproducibility is 0.982 and between-score agreement 0.023, and for dengue virus 3 envelope at 0.973 and 0.035.",
    "The disagreement is structured rather than random. The five scores fall into two groups by what they measure. The modal frequency and Shannon entropy both measure uniformity within a column and agree with each other at a median of 0.835. Relative entropy and Jensen-Shannon divergence both measure divergence from a background composition and agree at 0.793. BLOSUM62, which measures chemical similarity, sits nearer the second group, at 0.557 and 0.464, than the first, at 0.077 and 0.079. Agreement within a group has a median of 0.802 against 0.108 across groups, a difference of 0.694 at width 9 with an interval of 0.643 to 0.725. Scores built against a background resolve ties in part by composition: two positions that are both completely invariant receive different values according to which residue is fixed, with a rare residue scoring above a common one. That breaks ties, and the information it adds is compositional rather than conservational.",
    "The consequence can be stated directly rather than inferred. Holding the dominant residue fixed, every score rises as that residue becomes more frequent, with one exception: the BLOSUM62 score is not monotone in the frequency of glycine, whose self-similarity is lower than several of its cross-similarities. Across residues the picture differs sharply. Over 74,040 comparisons of a variable column against a fully invariant one, the modal frequency and Shannon entropy never rank the variable column higher. Relative entropy does so in 9.14 per cent of comparisons, Jensen-Shannon divergence in 4.91 and BLOSUM62 in 3.95. In the most extreme case a column of 97 tryptophans and 3 glutamines scores 5.86 under relative entropy against 3.52 for a column that is completely invariant for leucine. Two of the three scores that resolve ties most finely can therefore prefer a window that is less conserved than one they reject, which is the mechanism behind the disagreement rather than a restatement of it."
   ]
  },
  {
   "h": "More sequences improve resolution, and the sampling term is not monotonic",
   "p": [
    "Subsampling each antigen from 50 sequences upward shows that the degeneracy term under the modal frequency is not a fixed property of a protein. The tie-breaking baseline for measles haemagglutinin rises from 0.112 at 50 sequences to 0.897 at the full 4,185, and for influenza A H3 haemagglutinin from 0.510 to 0.998. At small sample sizes the window numerator can take at most about nine times n distinct values, which for a 600-window protein at 50 sequences is fewer than the number of windows, so ties are then forced by the arithmetic. At the sample sizes available the attainable grid exceeds the window count for all 31 antigens. A practical condition follows: resolution is impossible until the sequence count exceeds roughly the window count divided by the window width, and Figure 4a shows that resolution continues to improve well beyond that floor, while Figure 4b relates the baseline to resolution at full depth.",
    "The sampling term does not fall monotonically with sample size, contrary to our expectation. For measles haemagglutinin it rises from 0.040 at 100 sequences to 0.223 at full depth, and for respiratory syncytial virus F it peaks at 0.241 near 2,000 sequences before falling. Only influenza A H3 haemagglutinin, which resolves at small sample sizes, shows the declining limb alone, from 0.211 at 100 sequences to 0.035 at 19,215. Figure 4c shows the sampling term against depth for six antigens spanning the observed range. The two terms are not independent: where degeneracy is total there is no order for sampling to disturb, so the sampling term is small by default; as added sequences break ties, order appears and becomes sensitive to which sequences were drawn; only with further sequences does that sensitivity decline."
   ]
  },
  {
   "h": "Two further choices move the headline value without appearing as uncertainty",
   "p": [
    "Comparisons across antigens of unequal depth are often made at a matched sample size. Drawing one subsample of 1,000 sequences, as is usual, reports a quantity that depends on which subsample was drawn. Repeating the draw 30 times for each of the 23 eligible antigens gives a range across draws of up to 0.428 for respiratory syncytial virus F and 0.373 for enterovirus A71 VP1 at width 9, with a median range of 0.187 across the 23 eligible antigens. At width 15 the corresponding values are 0.422, 0.317 and 0.225. A single draw is not an estimate of the matched-size quantity. Figure 3a shows the range across draws for every eligible antigen.",
    "The bootstrap resamples database records, and records are redundant. Measles haemagglutinin has 4,185 records but 1,023 distinct sequences, with one haplotype appearing 1,209 times. Taking the distinct sequence as the resampling unit changes the tier Jaccard in 55 of 62 comparisons, by a mean of 0.036 and a maximum of 0.197. The width of the 95 per cent interval is almost unchanged, 0.387 against 0.386 on average, so the choice moves the location of the estimate without widening its stated uncertainty. Figure 3b compares the two resampling units. The two are not the same estimand, since resampling distinct sequences also reweights the frequency profile that defines the reference tier, and which unit is appropriate follows from whether the target of inference is the database as it stands or the set of observed haplotypes."
   ]
  },
  {
   "h": "The epitope evidence does not select among the scores, and the apparent recovery depends on how peptides are mapped",
   "p": [
    "An external criterion is needed before any score can be preferred. Linear epitopes were retrieved from the Immune Epitope Database for the twenty organism groups covering the panel (16), using organism strings discovered by querying the database rather than assumed. The retrieval was repeated on 24 December 2026 keeping the assay outcome of each record, which an earlier retrieval had discarded. Keeping it matters: across the twenty groups the proportion of records with no positive assay recorded ranges from 5.0 per cent to 73.3 per cent, and is 39.0 per cent for measles morbillivirus, 39.0 per cent for influenza A virus and 38.2 per cent for SARS-CoV-2. A peptide that was tested and not recognised is not evidence of recognition, so a mask built from all records is not a mask of experimentally supported regions.",
    "The mapping rule matters more. Peptides were mapped by exact substring match into each antigen's per-position modal consensus, which is the coordinate frame used throughout and which removes accessions, coordinate conventions and partial records. It also introduces a dependence the analysis cannot then control: a peptide maps only where every one of its residues is the modal residue, so the probability that a real peptide maps is an increasing function of the same windowed conservation the comparison is evaluating. The circular-shift null does not remove this, because it randomises where the mask sits while leaving the mask itself a conservation-derived object. Because the sequence sets are length matched and ungapped, the filter can be removed with no alignment step: a peptide found at any offset in any observed sequence already sits in the consensus frame.",
    "We therefore recomputed the recovery statistic under both mapping rules, with and without a positive-assay restriction, in a single analysis deposited as 62_epitope_mapping_audit.py. The circular-shift null is enumerated over all L-1 shifts rather than sampled, so the statistic carries no resampling noise of its own. Under the deposited rule, consensus mapping over all records, 13 of the 31 antigens carry enough contrast to test, and the median recovery in units of the null standard deviation is 2.02 for Shannon entropy, 1.98 for Jensen-Shannon divergence, 1.95 for the modal frequency, 1.65 for relative entropy and 1.52 for BLOSUM62, with 6 of 13 antigens above 1.96 under the modal frequency and 7 of 13 under Shannon entropy. Figure 6a shows coverage under the two mapping rules and Figure 6b recovery against the shifted null.",
    "Removing the conservation filter does not simply lower these values, it removes most of the antigens that produced them. Mapping into any observed sequence leaves only 6 antigens with contrast, and the seven that drop out are the seven that scored highest under the deposited rule, from measles haemagglutinin at 3.50 down to poliovirus VP1 at 1.95. The comparison between the two rules must therefore be made on the antigens both can test. Paired across those six, the median recovery falls from 1.46 to 0.99 for the modal frequency, from 1.49 to 0.94 for Shannon entropy, from 1.26 to 0.35 for Jensen-Shannon divergence and from 0.73 to 0.11 for relative entropy, while for BLOSUM62 it moves from 0.50 to 0.43, a median paired change of +0.03 that reverses the direction seen under the other four. The unpaired contrast between 1.95 and 0.99 is therefore mostly composition rather than mapping: the consensus-mapped median over the same six antigens is 1.46, not 1.95. Restricting to records with a positive assay and keeping the corrected mapping leaves 12 antigens, a median of 0.61 for the modal frequency, and no antigen above 1.96 under any score.",
    "The correct statement is narrower than either reading and weaker as evidence than the deposited version implied. The corrected mapping does not establish that the recovery is absent; it establishes that the statistic cannot be computed on the antigens that generated it, because under a mapping rule that does not condition the label on conservation, 25 of 31 antigens reach coverage at which no contrast remains. We therefore do not claim the recovery, and we withdraw the pairwise comparison that previously placed BLOSUM62 below the other four on this criterion, which rests on the mapping rule rather than on the records. Setting BLOSUM62 aside now rests on monotonicity alone, where it inverts in 3.95 per cent of 74,040 comparisons while the modal frequency and Shannon entropy never do. What survives in every variant is the negative result: the epitope evidence does not separate the five scores.",
    "Two further limitations bound what any version of this criterion could show. Coverage tracks curation effort rather than biology: the pools range from 100 records for mumps orthorubulavirus to 29,557 for SARS-CoV-2, a 296-fold span that no difference in the underlying immunology accounts for, and the antigens that retain contrast are those where effort is lowest or the mapping filter strongest. And the records are linear peptides, so the criterion is silent about the conformational and discontinuous determinants that dominate on the surface glycoproteins making up most of this panel. A linear-window conservation score and a linear-epitope database share a blind spot, and agreement between them does not close it."
   ]
  },
  {
   "h": "A rank correlation measures the tie-break, not the data",
   "p": [
    "Agreement between conservation scores has previously been measured with the Spearman rank correlation (12), which requires each window to hold a rank; where windows are tied, that rank comes from the sorting routine. Breaking the ties of one unchanged score vector twice and correlating the two results measures how much of a Spearman coefficient the tie-break alone produces. Across the 155 antigen and score combinations at width 9 the median is 1.0000, but the lower tail is severe: the minimum is 0.4885, for varicella-zoster virus glycoprotein E under Shannon entropy, where 0.016 of windows carry a distinct score. A rank correlation there reports roughly half agreement between two analyses of identical data. Kendall tau-b on the scores and the tier Jaccard index are exactly 1 in all 155, because neither reads the tie-break."
   ]
  },
  {
   "h": "A resolution threshold below which an ordered shortlist should not be reported",
   "p": [
    "The results above relate score resolution to the agreement an ordered shortlist retains, but a reader applying them needs a number. Across the 155 antigen and score combinations at width 9, the smallest distinct score fraction at or above which the tie-breaking baseline reaches 0.8 in at least 95 per cent of combinations is 0.330, with a cluster bootstrap interval over the 14 virus families of 0.190 to 0.365. At that threshold 132 of the 155 combinations qualify and 0.955 of them hold a baseline of at least 0.8, a proportion that turns on a single combination: dengue virus 3 E under modal residue frequency holds a baseline of 0.7998, and had it held 0.8002 the qualifying proportion would have been 0.962 and the threshold would have moved. Six qualifying combinations fall below the baseline, and one further failure would take the proportion to 0.947, below the 0.95 requirement; one grid step lower the proportion falls to 0.947. In the opposite direction, every combination with a distinct score fraction below 0.150 has a baseline under 0.5, that is, an ordered shortlist agreeing with an independently tie-broken ordering of the same scores on less than half of its top-weighted content. Permuting the baseline against resolution 2,000 times leaves 1,909 permutations with no qualifying threshold anywhere on the grid and the remaining 91 at 0.985 or above. That result confirms only that the two quantities are not independent, which the association reported above already establishes; it cannot discriminate between a threshold at 0.330 and one elsewhere in the resolving range, and should not be read as support for this particular value.",
    "Three limits attach to this number. The interval is wide, so the rule is defensible at its upper bound rather than its point estimate, and the value is specific to width 9 and to this panel. It also moves with the persistence of the agreement measure: recomputing the rule at 0.90 and 0.98, which place the expected evaluation depth at 10 and 50 windows against 20 here, gives 0.550 and 0.250 against 0.330 (17). The ordering of the scores is unchanged at every value tested, but the number is a property of the design, not of conservation. Applied to the panel itself, 23 of the 155 combinations fall below 0.330, concentrated in the two scores that read only the dominant residue: 14 of 31 antigens under modal residue frequency and 8 under normalised Shannon entropy, against none under relative entropy or Jensen-Shannon divergence and one under BLOSUM62."
   ]
  },
  {
   "h": "The best-resolving scores depend on a background that has to be chosen",
   "p": [
    "Relative entropy and Jensen-Shannon divergence resolve almost every window, but both are computed against a background composition, and that background is a modelling choice rather than a property of the data. Recomputing both against each antigen's own composition instead of the panel composition, over 124 antigen, score and width combinations, gives a median tier Jaccard of 0.379, range 0.053 to 0.905, and a median rank-biased overlap of 0.549, range 0.062 to 0.843. Changing the background therefore moves the selected windows about as far as changing the score does. A uniform background is not a third option: relative entropy against it is an affine decreasing function of the position entropy and reproduces the entropy ordering exactly, which was verified at a correlation of 1.0000000000 on every antigen in the panel.",
    "The two properties trade against one another: the scores that resolve fewest windows leave the ordering to the tie-break, and those that resolve almost all of them inherit the arbitrariness of the background instead. Neither failure is visible in the ranked table that such a pipeline reports."
   ]
  },
  {
   "h": "Measles haemagglutinin and fusion protein illustrate both failures",
   "p": [
    "Haemagglutinin and fusion protein are the conventional measles targets, haemagglutinin mediating receptor engagement through signalling lymphocytic activation molecule family member 1 on immune cells (18) and nectin-4 on epithelium (19), and fusion protein driving membrane fusion. Figure 5 shows both under all five scores.",
    "Under the modal frequency, haemagglutinin resolves 0.604 of its windows with 3 tied at the best score, a tie-breaking baseline of 0.897 and a bootstrap value of 0.668. Fusion protein resolves 0.269 with 25 windows tied at the best score, a baseline of 0.536 and a bootstrap value of 0.337. A pipeline reporting the top 20 windows of measles fusion protein under this score would be reporting a selection among 25 windows the score cannot distinguish.",
    "Under relative entropy both proteins resolve almost completely, 0.987 and 0.972, with baselines of 1.000 and 0.999 and bootstrap values of 0.983 and 0.991. By the usual criterion the rankings are excellent. The two scores nonetheless select disjoint shortlists for haemagglutinin, with a tier Jaccard of 0.000 and a rank-biased overlap of 0.021, and nearly disjoint ones for fusion protein, at 0.046 and 0.051. Each score reproducibly selects a set the other never selects.",
    "Agreement between scores is lower for these two antigens than the panel median. Across the ten pairs of scores at width 9, the median overlap of the ordered shortlist is 0.046 for haemagglutinin and 0.080 for fusion protein, against a panel median of 0.105, which places haemagglutinin sixth lowest of the 31 antigens. Four of the ten pairs select score-equivalence tiers for haemagglutinin that share no window at all, rising to six of ten at width 15. The lowest pair in both antigens is Shannon entropy against BLOSUM62, at 0.008 and 0.011. The highest is modal residue frequency against Shannon entropy, at 0.888 and 0.735, which is expected because both are computed from the residue counts alone without reference to a background composition. Two scores applied to the same 4,185 haemagglutinin sequences therefore select shortlists that in four cases out of ten have no window in common. These per-antigen summaries are computed in 65_measles_summary.py and deposited as results/measles_summary.json.",
    "The practical consequence for a measles antigen-selection pipeline is specific. Under relative entropy, haemagglutinin resolves 0.987 of its windows and fusion protein 0.972, with reproducibility under resampling of 0.982 and 0.991, and both clear the resolution condition at either width. Under the modal residue frequency, fusion protein falls to 0.269 and fails that condition, and the top 20 windows are drawn from 25 the score cannot separate. The choice between these two scores is not a refinement: it determines whether the output of the pipeline is a ranking or an arbitrary selection from a tie. Which of the resolving scores is biologically preferable is not settled by anything reported here, and the epitope evidence examined above does not settle it either. What the panel does establish is that the modal residue frequency is unsuitable for measles fusion protein at the sequence depth now available, and that any shortlist published for that antigen under that score should be read as one of many the score ranks equally."
   ]
  },
  {
   "h": "Discussion",
   "p": [
    "Two distinct failures affect conservation-based antigen selection, and they require different remedies. The first is degeneracy: a score that resolves few distinct windows yields a shortlist whose order is set by the sorting routine. This is measurable in advance from the fraction of windows carrying a distinct score, which predicts the degeneracy term under all five scores tested, and it is largely a property of the scoring function, severe for the modal residue frequency and absent for scores computed against a background composition.",
    "The second failure is not fixed by resolving ties, and resolving them can conceal it. Three of the five scores produce shortlists reproducible at a median of 0.98 under resampling, pooled across those three scores, and the same three disagree with the first two at a median of 0.08. Reporting a bootstrap interval alone conveys a precision the procedure does not have, because the dominant source of variation is the analyst's choice of score, not the sequence sample. Where the two were compared directly, within-score reproducibility exceeded between-score agreement for every antigen in the panel.",
    "We are not claiming that the five scores should agree. They measure different things by construction, and Capra and Singh showed that Jensen-Shannon divergence identifies functionally important residues better than Shannon entropy (10), so a score that disagrees with another is not thereby wrong. The claim is narrower and harder to avoid: the phrase conservation-based selection names a family of procedures whose outputs on the same data overlap by a median of 0.17, so a result reported without naming the score and without a sensitivity analysis across scores is not interpretable, and an uncertainty interval computed by resampling within one score understates the uncertainty that matters. The unit of analysis is a choice too: mean positional conservation over a window is not how often the whole peptide occurs in the sequence set, which is what a conservancy calculation reports (20).",
    "The results bear on which score to use, though not in the way we expected. On monotonicity, a measure that can rank a variable column above an invariant one is not measuring conservation alone, and relative entropy, Jensen-Shannon divergence and BLOSUM62 each do so while the modal frequency and Shannon entropy never do. On recovery of curated epitope regions, the apparent signal is not robust to the mapping rule and separates no score from another, so that criterion sets nothing aside. Monotonicity alone sets BLOSUM62, relative entropy and Jensen-Shannon divergence apart from the other two. No score escapes arbitrariness: the two that leave most windows tied hand the order to the sorting routine, and the two that resolve almost every window take their values from a background the analyst selects, which moves the shortlist about as far again. We had hoped the epitope data would select a score; they do not. That is informative about the field: the database that would adjudicate has near-total coverage of exactly the proteins where the question matters most, so 25 of 31 antigens offer no contrast once the mapping rule no longer conditions the label on conservation. Until an external criterion with contrast exists, the recommendation cannot be to use one score, and must be to report across scores.",
    "Stable ranking operators exist for this problem: the inflated top-k returns a larger set when the boundary is ambiguous and is provably stable without distributional assumptions (21). Its authors excluded exact ties from their own benchmark by design, adding a shrinkage term to the scores because without it many items tied near the top of the list, and characterising instability under frequent ties would then have depended on the tie-breaking rule rather than on the data (21). That dependence is what this panel measures, on scores where the ties are not removable.",
    "The design is a multiverse analysis over one analytic choice, reporting every defensible score rather than one (22). The practical recommendations follow. Report the distinct score fraction alongside any conservation-based ranking: it costs nothing and predicts whether the order carries information. On this panel the ordered output retained four fifths of its top-weighted content under tie-breaking alone above a distinct score fraction of 0.330 and less than half below 0.150, so a shortlist from a score resolving fewer than one window in six should be an unordered set. That boundary carries a wide interval and moves with the window width and the persistence parameter, so it is to be recomputed for a given design, not carried across designs. Report a top-weighted agreement measure taken in expectation over tie-breaks, since a set-overlap metric can indicate high reproducibility where the ordered output is least informative. Run the selection under at least one score from each group and report the overlap, and for a background-dependent score report it under a second background as well; where either overlap is low, the shortlist is a property of the choice and not of the data. State the resampling unit, and compare scores in exact arithmetic where possible.",
    "Several limitations bound these conclusions. The effective sample size for any association test is 14 virus families, not 31 antigens, and the design would not detect associations below about 0.5 on the tau-b scale, so what is reported here as undetected is not a demonstrated absence. The five scores are a sample of those in use; position-specific scoring matrices, phylogeny-aware and structure-weighted measures were not examined. The background dependence reported above was measured against one alternative, and other defensible backgrounds exist. The panel reflects what public databases hold, which is uneven, with two antigens truncated at the retrieval cap and composition shaped by surveillance effort rather than biology (23). The epitope comparison rests on 13 antigens under the deposited mapping and 6 under the corrected one, and the paired comparison between the two rules is available on those 6 alone, and epitope coverage records where a protein has been studied as much as where it is recognised. Windows without a mapped record are unannotated, not experimentally negative; the comparisons that did not survive correction do not establish equivalence; and coverage reflects the assays curated rather than immunogenicity. We analysed length-matched ungapped sequence sets rather than alignments, which avoids alignment-dependent artifacts, and gap-driven inflation of conservation with them (24), at the cost of excluding antigens whose records are dominated by fragments. Conservation is one input to antigen selection among several, and a window that is both conserved and uniquely scored is not thereby immunogenic.",
    "This work concerns a selection procedure and its statistical properties. It identifies no vaccine candidate, and nothing here indicates that any peptide or region is immunogenic, protective or safe. Licensed measles vaccines remain the established intervention, and the resurgence of measles in the Americas reflects gaps in vaccination coverage rather than any failure of those vaccines. No computational method addresses coverage."
   ]
  },
  {
   "h": "Methods",
   "p": [
    "Sequence retrieval and curation. Protein sequences were retrieved from GenBank through the NCBI E-utilities (25). Records were reduced to the modal sequence length and those containing any character outside the twenty standard amino acids were removed. A ledger reconciling every retrieved record to a named exclusion rule is deposited. Targets with a modal length below 200 residues or fewer than 100 retained sequences were excluded before any analysis. Because completeness of a multiple sequence alignment is itself a reporting variable (26), no alignment was constructed: analysis used length-matched ungapped sequence sets, so no column contains a gap character and gap-driven inflation of conservation cannot arise.",
    "Conservation scores. For a sequence set of n sequences and length L, let c be the vector of twenty residue counts at a position and p the corresponding frequencies. The modal score is the largest element of c over n. The Shannon score is 1 minus the Shannon entropy of p over log2 of 20 (8). The relative entropy score is the Kullback-Leibler divergence of p from a background composition q in bits, the quantity displayed as information content in a sequence logo (9). The Jensen-Shannon score is the Jensen-Shannon divergence between p and q in bits, as used for conservation by Capra and Singh (10). The BLOSUM62 score is the sum of matrix entries over all pairs of sequences at the position, divided by the number of pairs, with the matrix taken from its distributed data file rather than transcribed (11). The background q is the aggregate residue composition of the 31 included antigens and is deposited. A window score is the mean of the per-position values over the window.",
    "Exact and canonical comparison. The modal and BLOSUM62 window scores have integer numerators over a denominator fixed within a sequence set, so equality is exact. The other three are canonicalized by sorting the window values and grouping at a tolerance of 1e-12 by single linkage, each window taking its group index; all downstream comparisons use those integers. The tolerance is justified against the float64 error bound in Results, and the grouping is checked against the structural criterion that windows with identical multisets of per-position counts must be equal.",
    "Score-equivalence tier. The tier at depth k comprises every window scoring at least as well as the k-th best. k was fixed at 20. Agreement between tiers is the Jaccard index. The tier is invariant to tie-breaking, unlike a nominal top-k list.",
    "Top-weighted agreement. Rank-biased overlap (15) was computed as the expectation over independent uniform tie-breaking, by the closed-form inclusion probabilities given in Results, with persistence 0.95 and 0.90, truncated at depth 400 where the protein is longer, which leaves a residual below 0.95 to the power 400, or 1.2 by 10 to the power -9. The tie treatment follows the statistical convention of Kendall (4); a generalised tie-aware formulation has been given by Corsi and Urbano (5,6), and the expectation-over-tie-breaks construction used here is defined explicitly above and is not claimed to be identical to theirs. Implementation self-tests are deposited.",
    "Rank correlation. Kendall tau-b was computed on the canonical scores rather than on tie-broken rank positions, so that the tie correction applies. No metric was computed from tie-broken rank positions. Rank-biased overlap is used throughout in its expected form under uniform tie breaking, which is a function of the score vector and not of any one tie break.",
    "Resampling. Nonparametric bootstrap resampling (27) used 400 replicates per antigen and score for the multi-score analysis, every replicate entering every statistic and 1,000 for the single-score analyses, with intervals at the 2.5 and 97.5 percentiles. The Monte Carlo standard error of a bootstrap mean at 400 replicates was measured directly as the standard deviation of the per-replicate values over the square root of their number. It is below 0.001 for relative entropy, Jensen-Shannon divergence and BLOSUM62 and reaches 0.005 for the modal frequency and Shannon entropy, which resolve fewest windows, so the per-antigen values reported for measles in Table 3 and Figure 5 were recomputed at 3,000 replicates, where that error is below 0.0018. Panel-wide quantities are medians and rank correlations over 31 antigens and are unaffected at the precision reported. Bootstrap multiplicities are integers, so the exact treatment applies to replicates. The matched-size analysis drew 30 independent subsamples of 1,000 sequences per antigen. The redundancy analysis compared the database record, the distinct sequence and a multiplicity-capped unit as the resampling unit.",
    "Inference. The unit of observation is the antigen within a window width, so widths are separate tests rather than pooled rows, which would count each sequence set twice. Antigens are not independent: they fall into 14 virus families, assigned from NCBI Taxonomy records retrieved on 20 November 2026 rather than from memory, with six Flaviviridae and five Orthomyxoviridae among them. Uncertainty was obtained from a bootstrap resampling families with replacement and taking every antigen in each drawn family, with 10,000 resamples, and two-sided p-values by inversion. The Holm procedure was applied within each of two prespecified families, reported separately and never pooled. The first holds the six cluster-aware hypotheses H1 to H3 at widths 9 and 15, which test whether degeneracy predicts irreproducibility, whether sequence depth predicts the sampling term, and whether the two terms are independent. The second holds the fourteen multiscore tests Q1 to Q3, which carry the five-score comparison. Adjusted values quoted for the first family are multiplied by six and those for the second by fourteen, and Figure 1a annotates two members of the first. Absence of a detected association was assessed by two one-sided tests against a smallest effect size of interest of 0.2 on the tau-b scale. This test rejected for none of the hypotheses to which it was applied, and could not have: with 14 clusters the cluster bootstrap intervals for those tests span from 0.80 to 0.84 in width against an equivalence window of 0.4, so the design can fail to detect an association but cannot establish its absence. The negative results here are accordingly reported as failures to detect. Power was obtained by simulation from a Gaussian copula with 4,000 datasets per point: with 14 clusters the design reaches 80 per cent power at tau-b of 0.52 at the nominal level, 0.67 at the Holm-adjusted level for the first of the fourteen multiscore tests and 0.63 for the first of the six cluster-aware tests for the first ordered test.",
    "Reproducibility of the computation. Every antigen and every draw takes its seed from a SHA-256 key over a master seed, the antigen name and the purpose of the draw, so a run resumed partway reproduces a run performed in one pass, verified by executing the five-score pipeline over the panel twice, once in a single pass and once one antigen at a time in reverse order, and comparing 1,160 numeric fields with no differences. The single-score analysis was reimplemented independently in base R with no package dependencies, and the comparison was executed rather than described.",
    "Epitope mapping and recovery. Linear epitope records were retrieved from the Immune Epitope Database query interface for twenty organism groups. The organism strings were discovered by probing the database field with short distinctive fragments and reading back the values in use, and are deposited with the date of retrieval; they are a mixture of current binomials and legacy names and cannot be reconstructed from memory. Records were deduplicated by structure identifier, which collapses the 56 records that the twenty organism pools return more than once and leaves 76,874 distinct records from 76,930 retrieved rows, then filtered to peptides of at least eight residues composed only of the twenty standard amino acids, and mapped by exact substring search, marking every occurrence while counting each record once. Two mapping rules were applied and are reported separately. The first searches each antigen's per-position modal consensus, which is the coordinate frame used throughout; the second searches every observed sequence and accepts a peptide found at any offset in any of them, which removes the dependence of the label on conservation. Each rule was run over all records and over the subset carrying a positive assay outcome, giving the four variants reported. The circular-shift null enumerates all L-1 shifts of the coverage mask rather than sampling them, so the recovery statistic has no resampling variance of its own. The two rules differ in their exposure to chance matches, and the difference is large. Under the panel's own residue composition the per-site identity is 0.0593, so an eight-residue peptide, the shortest accepted, matches a given site with probability 1.5 by 10 to the power -10. Searching one consensus of a few hundred residues gives a chance-match probability between 3.4 by 10 to the power -8 and 1.9 by 10 to the power -7 across the included antigens, which is negligible. Searching every observed sequence raises it by the depth of the curated set, to between 1.0 by 10 to the power -5 and 1.6 by 10 to the power -3, the maximum being influenza A H3 haemagglutinin with 19,215 analysed sequences. Chance matches are one-sided, adding coverage rather than removing it, so they push the corrected mapping toward the saturation reported in Results. The probability falls by a factor of 0.0593 for each residue beyond eight, so the exposure is confined to the shortest accepted peptides. These values are computed in 64_chance_match.py and deposited as results/chance_match_by_mapping.json. Over-retrieval is harmless by construction, since a peptide curated from one serotype counts for another only if that exact sequence is present in the second reference. A window was labelled supported when at least half its positions were covered. Recovery is the tie-corrected rank-sum statistic, equal to the probability that a supported window outranks an unsupported one with ties counting one half. The null was generated by 1,000 circular shifts of the coverage mask, which preserves the coverage fraction and the block length multiset and destroys only the alignment; the reported quantity is the observed statistic minus the null mean in units of the null standard deviation. An antigen entered the analysis only when at least 20 windows fell in each class.",
    "Rank correlation against tie-breaking. For each antigen and score at width 9 the canonical window score vector was broken into ranks twice with independent uniform keys, and the Spearman correlation between the two rank vectors was computed, 20 times per combination. Any departure from 1 is produced by the tie-break, since the scores are identical. The implementation was checked against two cases with known answers: all-distinct scores, where the correlation must be exactly 1, and all-tied scores, where two independent permutations give a mean near zero.",
    "Background sensitivity. Relative entropy and Jensen-Shannon divergence were recomputed against each antigen's own amino acid composition in place of the panel composition, and the resulting window orderings compared with the tier Jaccard index and rank-biased overlap at width 9 and width 15. A uniform background was examined and set aside: relative entropy against it equals the logarithm of 20 minus the position entropy, so it reproduces the entropy ordering, and the identity was verified at a correlation of 1.0000000000 on all 31 antigens before the comparison was dropped.",
    "Tie-aware agreement. Agreement between two ranked lists was measured with rank-biased overlap, which weights the top of the list more heavily than the tail (15), taken in expectation over independent uniform tie-breaking rather than from one arbitrary break. The expectation is available in closed form. For scores s at depth d, let v be the d-th largest score, G the count of scores strictly greater than v and m the count equal to v; an item enters the top-d set with probability 1 if its score exceeds v, with probability (d minus G) over m if it equals v, and otherwise 0. Because two lists are broken independently, the expected intersection is the sum over items of the product of the two inclusion probabilities. With no ties the quantity reduces to ordinary rank-biased overlap. Persistence was set to 0.95, giving an expected examination depth of 20, matched to the tier depth used throughout.",
    "Persistence sensitivity. The tie-breaking baseline and the resolution threshold were recomputed at persistence values of 0.90, 0.95 and 0.98, which set the expected evaluation depth of the agreement measure to 10, 20 and 50 windows (17). The value of 0.95 used throughout matches the expected depth to the tier depth of 20. Truncation was at depth 800. An existing implementation of the rank-biased family is available (28); the tie-aware expectation under uniform tie-breaking required here was implemented directly from its closed form (5,6) and verified against Monte Carlo simulation.",
    "Relation to stable ranking operators. The score-equivalence tier used here, every window scoring at least as well as the k-th best, is the zero-tolerance limit of the inflated top-k operator of Liang and colleagues (21). That operator returns at least k items for any score vector and more than k when the boundary is ambiguous, and it is accompanied by a stability guarantee that holds without distributional assumptions. Two qualifications are needed before the analogy is used. First, at zero tolerance their inflated top-k and their fixed-margin comparator coincide, so the limit identifies a set rather than one of their two operators. Second, their guarantee pairs the inflation tolerance with the tolerance at which the scoring algorithm itself is stable, so it does not transfer to a zero-tolerance set: the conservation scores used here are not invariant to removing a sequence, since every per-position modal count can change, and the matched tolerance is therefore strictly positive. We take the tier as a tie-invariant set-valued summary, not as an operator carrying their guarantee.",
    "Resolution threshold. For a grid of candidate thresholds on the distinct score fraction in steps of 0.005, the proportion of antigen and score combinations at or above the threshold whose tie-breaking baseline reached 0.8 was computed, and the smallest threshold at which that proportion reached 0.95 was taken as the rule. The converse rule took the largest threshold below which the baseline was under 0.5 in at least 0.95 of combinations. Uncertainty came from the same cluster bootstrap over the 14 virus families used elsewhere, with 10,000 resamples. No functional form was fitted. The rule was checked against the grid step, against the minimum cell count and against permutation of the baseline with respect to resolution, and the checks are deposited.",
    "Score monotonicity. Each score was evaluated on synthetic columns of 100 sequences. Within a fixed dominant residue, the residue frequency was raised from 10 to 100 in steps of 5 and the score required to increase. Across residues, 4,000 random variable columns of two to five residues were compared against each of the twenty fully invariant columns, giving 74,040 comparisons, and the proportion in which the variable column scored higher was recorded. The earlier orientation test, comparing one invariant column against one uniform column, passed for all five scores and was insufficient; the register records it as such.",
    "Audit. The analysis code was audited against a prespecified list of defect classes covering double counting, off-by-one and coordinate conventions, ties and arbitrary ordering, leakage between selection and evaluation, filter order, silent coercion, seed handling, parser recall, numerical precision and dtype, the resampling unit, external identifiers and tables, and aggregation over unequal groups. Each class was tested by an executed test rather than by reading the code. The register records classes found clean as well as defects found, names the tests that could not have detected their target, and names every reported quantity whose correctness could not be established. It is deposited in full.",
    "Use of large language models. Claude (Anthropic) was used to write and revise the analysis code, to execute the defect audits recorded in the deposited register, and to draft and revise the text of this manuscript. Every reported value traces to a deposited result file produced by deposited code, and the authors have reviewed the code, the result files and the text and are responsible for the content.",
    "Withdrawn first version of the epitope comparison. The first version was withdrawn and rebuilt, for the same class of error this paper is about. That version mapped epitopes by curated coordinates against reference accessions that had not been checked: one haemagglutinin record served three influenza subtypes, a 326-residue rotavirus VP7 record served the 775-residue VP4 protein, and a partial dengue type 2 envelope record served all four serotypes, while the organism query used colloquial virus names against a field holding current taxonomic binomials, so several queries returned nothing and the affected antigens were recorded as lacking data when the query had failed. Substituting corrected lengths would not have repaired it. The rebuilt version maps by exact peptide substring into each antigen's own reference, which removes accession identity, coordinate conventions and partial records together, and queries organism strings discovered from the database rather than assumed. Both versions are in the defect register."
   ]
  }
 ],
 "fig1": "Figure 1. Irreproducibility under the modal frequency score separates into a degeneracy term and a sampling term. (a) Each term against the fraction of windows carrying a distinct score, for 62 antigen and width combinations; Kendall tau-b and its interval are computed within each width over 31 antigens with uncertainty from a bootstrap over the 14 virus families, and the values shown are for width 9. (b) Tier Jaccard against rank-biased overlap, coloured by distinct score fraction; the dashed line is equality, and points fall below it only in the low-resolution region, where the candidate set is stable while its order is arbitrary. (c) Decomposition at width 9, ordered by score resolution, into retained agreement, the part lost to sampling and the part lost to degeneracy.",
 "fig2": "Figure 2. Score choice dominates both resolution and selection. (a) Fraction of windows carrying a distinct score, width 9, one point per antigen, bar at the median. (b) Rank-biased overlap between a ranking and its bootstrap replicates. (c) Median agreement between every pair of scores on identical data with no resampling, with within-score reproducibility on the diagonal. (d) Per antigen, median within-score reproducibility against median between-score agreement; the dashed line is equality.",
 "fig3": "Figure 3. Two choices that move the headline value without widening its stated uncertainty. (a) Tier Jaccard across 30 independent subsamples of 1,000 sequences, for the 23 antigens with sufficient depth; grey shows the full range across draws and blue the 95 per cent interval. (b) Tier Jaccard with the database record as the resampling unit against the distinct sequence as the unit, coloured by the fraction of records that are redundant.",
 "fig4": "Figure 4. Dependence on sequence depth under the modal frequency score. (a) Tie-breaking baseline against the number of sequences used, logarithmic axis, for all 31 antigens with four highlighted. (b) Baseline against the fraction of windows carrying a distinct score at full depth. (c) The sampling term against sequence depth for six antigens spanning the observed range; the term is not monotonic.",
 "fig6": "Figure 6. Recovery of curated epitope regions under four mapping and assay variants. (a) Fraction of each reference covered by at least one mapped Immune Epitope Database peptide, under the consensus mapping and under mapping into any observed sequence. (b) Recovery above a null in which the coverage mask is circularly shifted, in units of the null standard deviation, one point per antigen at width 9, with the median marked. The dashed line is 1.96. The null enumerates all L-1 circular shifts rather than sampling them. Antigens whose coverage leaves fewer than 20 windows in either class are not testable and are not plotted.",
 "fig5": "Figure 5. Measles haemagglutinin and fusion protein under the five scores, width 9. The orange mark is the tie-breaking baseline obtained with no resampling, the blue point the value with sampling, and the grey bar the sampling term. The fraction of windows carrying a distinct score is given for each score. The caption below each panel gives the agreement between the modal frequency and relative entropy tiers on identical data.",
 "table1Title": "Table 1. Targets excluded before analysis by the prespecified inclusion rule, which required a modal sequence length of at least 200 residues and at least 100 retained sequences.",
 "table1": [
  [
   "Target",
   "Modal length",
   "Retained sequences",
   "Failing criterion"
  ],
  [
   "Hepatitis A virus VP1",
   "110",
   "314",
   "Modal length"
  ],
  [
   "Hepatitis E virus ORF2",
   "137",
   "2,512",
   "Modal length"
  ],
  [
   "HIV-1 gp120",
   "64",
   "621",
   "Modal length"
  ],
  [
   "Human papillomavirus 18 L1",
   "568",
   "56",
   "Sequence count"
  ],
  [
   "Measles virus nucleoprotein",
   "150",
   "2,880",
   "Modal length"
  ],
  [
   "Norovirus VP1",
   "94",
   "551",
   "Modal length"
  ],
  [
   "Yellow fever virus E",
   "493",
   "27",
   "Sequence count"
  ],
  [
   "Zika virus E",
   "251",
   "30",
   "Sequence count"
  ]
 ],
 "table2Title": "Table 2. The five conservation scores, with the median across the 31 antigens at window width 9 of the fraction of windows carrying a distinct score and of the rank-biased overlap between a ranking and its bootstrap replicates. Every score is larger on a fully invariant column than on a uniform one. The final column gives the proportion of 74,040 comparisons in which a variable column outscored a fully invariant one, which is the degree to which a score departs from being a measure of conservation alone.",
 "table2": [
  [
   "Score",
   "What it uses",
   "Arithmetic",
   "Distinct fraction",
   "Within-score RBO",
   "Inversions"
  ],
  [
   "Modal frequency",
   "Frequency of the commonest residue",
   "Integer, exact",
   "0.361",
   "0.566",
   "0.00%"
  ],
  [
   "Shannon",
   "Entropy of the residue distribution",
   "Canonicalized",
   "0.855",
   "0.558",
   "0.00%"
  ],
  [
   "Relative entropy",
   "Divergence from the panel background",
   "Canonicalized",
   "0.987",
   "0.988",
   "9.14%"
  ],
  [
   "Jensen-Shannon",
   "Divergence from the panel background",
   "Canonicalized",
   "0.987",
   "0.965",
   "4.91%"
  ],
  [
   "BLOSUM62",
   "Pairwise chemical similarity",
   "Integer, exact",
   "0.965",
   "0.981",
   "3.95%"
  ]
 ],
 "table3Title": "Table 3. Measles antigens under the five scores at window width 9. The tie-breaking baseline is the expected rank-biased overlap between two independent tie-breaks of one score vector, with no resampling. The final column gives agreement with the modal frequency tier on identical data. Bootstrap values are the mean over 3,000 resamples; at width 9 the Monte Carlo standard error is at most 0.0005 for relative entropy, Jensen-Shannon divergence and BLOSUM62 and at most 0.0018 for the modal frequency and Shannon entropy, which resolve fewest windows. The 95 per cent bootstrap interval is wider than the Monte Carlo standard error by two orders of magnitude and is given per antigen and score in the deposited result files.",
 "table3": [
  [
   "Antigen",
   "Score",
   "Distinct fraction",
   "Tied at best",
   "Baseline",
   "With sampling",
   "Tier J vs modal"
  ],
  [
   "MeV H",
   "Modal frequency",
   "0.604",
   "3",
   "0.897",
   "0.668",
   "1.000"
  ],
  [
   "MeV H",
   "Shannon",
   "0.878",
   "3",
   "0.923",
   "0.679",
   "0.760"
  ],
  [
   "MeV H",
   "Relative entropy",
   "0.987",
   "1",
   "1.000",
   "0.983",
   "0.000"
  ],
  [
   "MeV H",
   "Jensen-Shannon",
   "0.987",
   "1",
   "0.999",
   "0.968",
   "0.025"
  ],
  [
   "MeV H",
   "BLOSUM62",
   "0.970",
   "1",
   "1.000",
   "0.985",
   "0.000"
  ],
  [
   "MeV F",
   "Modal frequency",
   "0.269",
   "25",
   "0.536",
   "0.337",
   "1.000"
  ],
  [
   "MeV F",
   "Shannon",
   "0.443",
   "25",
   "0.537",
   "0.338",
   "1.000"
  ],
  [
   "MeV F",
   "Relative entropy",
   "0.972",
   "1",
   "0.999",
   "0.991",
   "0.046"
  ],
  [
   "MeV F",
   "Jensen-Shannon",
   "0.972",
   "1",
   "0.999",
   "0.959",
   "0.071"
  ],
  [
   "MeV F",
   "BLOSUM62",
   "0.827",
   "1",
   "0.998",
   "0.991",
   "0.000"
  ]
 ],
 "decl": [
  [
   "Data availability",
   "All sequence data were retrieved from public databases. Retrieval scripts, the provenance record for every accession with its retrieval date, the curation ledger, the panel background composition and all result files in JSON are deposited in the repository accompanying this article. No new sequences were generated. The exact state of the deposit analysed here is archived at Zenodo under DOI 10.5281/zenodo.25640445, which corresponds to release v1.0.1 of https://github.com/AlexCaFu/antigen-selection-reproducibility. The concept DOI 10.5281/zenodo.25638692 resolves to the most recent version. The deterministic columns of Table 3 and the panel-wide quantities trace to results/multiscore.json, which holds the 400 resample run. The bootstrap column of Table 3 and the corresponding values in Figure 5 are the 3,000 resample means and trace to results/bootstrap_mcse.json."
  ],
  [
   "Code availability",
   "All analysis code is deposited, comprising the Python pipeline for all five scores, two independent base R reimplementations with their executed verification output, one covering the modal frequency pipeline and one covering the five scores including rank-biased overlap, the implementation self-tests for the top-weighted metric, the figure scripts, and a SHA-256 manifest of every deposited file. The deposited scripts resolve their inputs relative to the deposit and read the compressed sequence files as shipped. The defect register is deposited in full, including the classes found clean and the quantities that were withdrawn."
  ],
  [
   "Ethics",
   "The analyses used published literature and public, de-identified data: nucleotide and protein sequence records retrieved from NCBI GenBank and curated linear epitope records retrieved from the Immune Epitope Database. No participants were recruited, no identifiable data were handled, and no new ethical approval was sought."
  ],
  [
   "Author contributions",
   "MMS-O: Investigation, Methodology, Validation, Writing - original draft, Writing - review and editing. MTH-H: Conceptualization, Methodology, Supervision, Validation, Writing - original draft, Writing - review and editing. LRF-R: Investigation, Validation, Writing - review and editing. NSN-S: Investigation, Methodology, Validation, Writing - review and editing. EEJG: Resources, Validation, Writing - review and editing. EP-C: Supervision, Validation, Writing - review and editing. SM-C: Investigation, Validation, Writing - review and editing. GC-H: Supervision, Validation, Writing - review and editing. HAC-F: Conceptualization, Data curation, Formal analysis, Investigation, Methodology, Project administration, Software, Supervision, Validation, Visualization, Writing - original draft, Writing - review and editing."
  ],
  [
   "Funding",
   "This work was supported by Tecnológico Nacional de México through research grant 26554.26-P to HAC-F, awarded under the 2026 call for projects in scientific, humanistic, technological development and innovation research. The funder had no role in the design of the study, in the collection, analysis or interpretation of data, in the writing of the manuscript, or in the decision to submit it for publication."
  ],
  [
   "Acknowledgments",
   "EP-C and HAC-F are members of the Comité Científico de Salud de los Servicios de Salud de Oaxaca (SSO), México. MTH-H, EP-C and HAC-F are members of the Comité Oaxaqueño de Trombosis, Hemostasia y Endotelio (COTHE) de los SSO, México."
  ],
  [
   "Conflict of interest",
   "The author(s) declared that this work was conducted in the absence of any commercial or financial relationships that could be construed as a potential conflict of interest. The authors MTH-H and HAC-F declared that they were editorial board members of Frontiers at the time of submission. This had no impact on the peer review process and the final decision."
  ],
  [
   "Generative AI statement",
   "The authors declare that generative artificial intelligence was used in the creation of this manuscript. Claude (Anthropic), accessed through the Claude application at claude.ai, was used to write and revise the analysis code, to execute the adversarial code audits recorded in the deposited defect register, and to draft and revise the manuscript text. The model version in use for the final analysis and revision was Claude Opus 5; earlier stages of the work used earlier versions of the same model family. All analyses were re-executed and every numerical result was verified by the authors against the deposited result files, and two independent reimplementations in base R were used to check the computations reported here. The authors take full responsibility for the content of this article."
  ]
 ],
 "refs": [
  "1. Lin J, Yang P. The impact of score ties on repeatability in document ranking. In: Proceedings of the 42nd International ACM SIGIR Conference on Research and Development in Information Retrieval. New York: ACM (2019). p. 1125-1128. doi: 10.1145/3331184.3331339",
  "2. Ma SD, Cheng PJ. Are we really making progress in group recommendation? Unmasking the tie-breaking illusion. In: Proceedings of the 20th ACM Conference on Recommender Systems. New York: ACM (2026). p. 861-869. doi: 10.1145/3773078.3831853",
  "3. Guo C, Chen H, Zhu Y, Li Y. Tie handling is part of the evaluation protocol: an order-invariance audit for tie-heavy recommender scores. In: FRAME 2026: Methodology First, Rethinking Research Assessment in RecSys. CEUR Workshop Proceedings vol. 4341, paper 2. Aachen: CEUR-WS (2026). Available from: https://ceur-ws.org/Vol-4341/paper2.pdf (Accessed December 24, 2026)",
  "4. Kendall MG. The treatment of ties in ranking problems. Biometrika. (1945) 33:239-251. doi: 10.1093/biomet/33.3.239",
  "5. Corsi M, Urbano J. The treatment of ties in rank-biased overlap. In: Proceedings of the 47th International ACM SIGIR Conference on Research and Development in Information Retrieval. New York: ACM (2024). p. 251-260. doi: 10.1145/3626772.3657700",
  "6. Corsi M, Urbano J. How do ties affect the uncertainty in rank-biased overlap? In: Proceedings of the 2024 Annual International ACM SIGIR Conference on Research and Development in Information Retrieval in the Asia Pacific Region. New York: ACM (2024). p. 125-134. doi: 10.1145/3673791.3698422",
  "7. Vigna S. A weighted correlation index for rankings with ties. In: Proceedings of the 24th International Conference on World Wide Web. Republic and Canton of Geneva: International World Wide Web Conferences Steering Committee (2015). p. 1166-1176. doi: 10.1145/2736277.2741088",
  "8. Shannon CE. A mathematical theory of communication. Bell Syst Tech J. (1948) 27:379-423. doi: 10.1002/j.1538-7305.1948.tb01338.x",
  "9. Schneider TD, Stephens RM. Sequence logos: a new way to display consensus sequences. Nucleic Acids Res. (1990) 18:6097-6100. doi: 10.1093/nar/18.20.6097",
  "10. Capra JA, Singh M. Predicting functionally important residues from sequence conservation. Bioinformatics. (2007) 23:1875-1882. doi: 10.1093/bioinformatics/btm270",
  "11. Henikoff S, Henikoff JG. Amino acid substitution matrices from protein blocks. Proc Natl Acad Sci U S A. (1992) 89:10915-10919. doi: 10.1073/pnas.89.22.10915",
  "12. Johansson F, Toh H. A comparative study of conservation and variation scores. BMC Bioinformatics. (2010) 11:388. doi: 10.1186/1471-2105-11-388",
  "13. Mofidi Chelan E, Pourseif MM, Zarebkohan A, Ghasemi Moghaddam H, Kiani J, Tohidkia MR, et al. Antigen prioritization and selection for vaccine design and development: a comprehensive pipeline. Biotechnol Adv. (2027) 94:109063. doi: 10.1016/j.biotechadv.2026.109063",
  "14. Rigo MM, Fasoulis R, Conev A, Hall-Swan S, Antunes DA, Kavraki LE. SARS-Arena: sequence and structure-guided selection of conserved peptides from SARS-related coronaviruses for novel vaccine development. Front Immunol. (2022) 13:931155. doi: 10.3389/fimmu.2022.931155",
  "15. Webber W, Moffat A, Zobel J. A similarity measure for indefinite rankings. ACM Trans Inf Syst. (2010) 28:20. doi: 10.1145/1852102.1852106",
  "16. Vita R, Blazeska N, Marrama D, IEDB Curation Team Members, Duesing S, Bennett J, et al. The Immune Epitope Database (IEDB): 2024 update. Nucleic Acids Res. 2025;53(D1):D436-43. doi: 10.1093/nar/gkae1092",
  "17. Moffat A. Targeted parameter selection for rank-biased measurement. In: Proceedings of the 49th International ACM SIGIR Conference on Research and Development in Information Retrieval. New York: ACM (2026). p. 4005-4009. doi: 10.1145/3805712.3809898",
  "18. Tatsuo H, Ono N, Tanaka K, Yanagi Y. SLAM (CDw150) is a cellular receptor for measles virus. Nature. (2000) 406:893-897. doi: 10.1038/35022579",
  "19. Mühlebach MD, Mateo M, Sinn PL, Prüfer S, Uhlig KM, Leonard VHJ, et al. Adherens junction protein nectin-4 is the epithelial receptor for measles virus. Nature. (2011) 480:530-533. doi: 10.1038/nature10639",
  "20. Bui HH, Sidney J, Li W, Fusseder N, Sette A. Development of an epitope conservancy analysis tool to facilitate the design of epitope-based diagnostics and vaccines. BMC Bioinformatics. (2007) 8:361. doi: 10.1186/1471-2105-8-361",
  "21. Liang R, Soloff JA, Barber RF, Willett RM. Assumption-free stability for ranking problems. Trans Mach Learn Res. (2026). Available from: https://openreview.net/forum?id=Z4oIsrGqek (Accessed December 24, 2026). doi: 10.48550/arXiv.2506.02257",
  "22. Steegen S, Tuerlinckx F, Gelman A, Vanpaemel W. Increasing transparency through a multiverse analysis. Perspect Psychol Sci. (2016) 11:702-712. doi: 10.1177/1745691616658637",
  "23. Chorlton SD. Ten common issues with reference sequence databases and how to mitigate them. Front Bioinform. (2024) 4:1278228. doi: 10.3389/fbinf.2024.1278228",
  "24. Karagöl T, Karagöl A. Two opposite failure modes in alignment-based conservation scores, one inflating and one concealing constraint, are computable before the score is used. bioRxiv [Preprint]. (2026). doi: 10.64898/2026.10.20.760363",
  "25. Sayers EW, Cavanaugh M, Frisse L, Pruitt KD, Schneider VA, Underwood BA, et al. GenBank 2025 update. Nucleic Acids Res. 2025;53(D1):D56-61. doi: 10.1093/nar/gkae1114",
  "26. Wong TKF, Kalyaanamoorthy S, Meusemann K, Yeates DK, Misof B, Jermiin LS. A minimum reporting standard for multiple sequence alignments. NAR Genom Bioinform. 2020;2(2):lqaa024. doi: 10.1093/nargab/lqaa024",
  "27. Efron B. Bootstrap methods: another look at the jackknife. Ann Stat. (1979) 7:1-26. doi: 10.1214/aos/1176344552",
  "28. Moffat A, Mackenzie J, Mallia A, Petri M. A flexible resource for top-weighted comparisons between sets and rankings. In: Proceedings of the 48th International ACM SIGIR Conference on Research and Development in Information Retrieval. New York: ACM (2025). p. 3408-3411. doi: 10.1145/3726302.3730306"
 ]
};
