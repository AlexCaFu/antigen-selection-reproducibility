module.exports = {
 date: "To be dated on submission",
 to: [
  "Prof. Rekha Khandia, Prof. Tiratha Raj Singh, Dr Mohit Kamthania,",
  "Prof. Brigitte Vannier and Prof. Pedro A. Reche",
  "Topic Editors, \u201cAdvances and challenges in reverse vaccinology: From genomics to next-generation vaccines\u201d",
  "Frontiers in Immunology, Vaccines and Molecular Therapeutics"
 ],
 subject: "Submission of an Original Research manuscript",
 body: [
  "Dear Topic Editors,",

  "We submit for your consideration the manuscript \u201cConservation-based antigen selection depends more on the choice of score than on the sequence data: an audit of five scores across 31 viral vaccine targets\u201d as an Original Research article for the Research Topic \u201cAdvances and challenges in reverse vaccinology: From genomics to next-generation vaccines\u201d.",

  "Reverse vaccinology pipelines almost always begin the same way. A window is passed along a candidate antigen, each position receives a conservation score, the window scores are sorted, and the highest-scoring windows are carried forward. The scoring function at that first step is rarely reported as a choice, and its consequences for what is carried forward have not been measured systematically. We measured them. Across 31 viral antigens from 14 virus families and 95,155 sequences, under five conservation scores that are all computable from the same length-matched ungapped sequence sets, the ordered shortlist is governed more by which score was used than by the sequence data the score was computed from. The median top-weighted agreement between two defensible scores applied to identical sequences is 0.17, and 47 of 310 pairwise comparisons select candidate sets that share no window at all.",

  "The irreproducibility separates cleanly into two terms. A degeneracy term arises because a score takes few distinct values over overlapping windows, so the ordering within a block of tied windows is set by the sorting routine rather than by the data. A sampling term arises because the sequence set is finite. Degeneracy dominates, and it is a property of the scoring function rather than of the protein: the modal residue frequency resolves a median 0.36 of windows while relative entropy resolves 0.99. We give an operating condition on score resolution, with its uncertainty, below which an ordered shortlist should not be reported at all.",

  "We believe this fits the Research Topic directly. Among the themes you invite are standardized workflows, benchmarks and validation pipelines for antigen prediction, and the computational hurdles that stand between discovery and deployment. This manuscript is a benchmark of the first computational step of those workflows, and it ends in reporting requirements that a pipeline can adopt without changing its biology.",

  "We should be explicit about the journal's standard for computational studies of public data, because our manuscript meets it in a particular way rather than in the usual way. The conclusions here are not biological claims about a pathogen or a host, and there is accordingly no biological assertion for a cell or an animal to validate. The estimand is the behaviour of a selection procedure under two interventions that a laboratory cannot perform: changing the scoring function while holding the sequences fixed, and resampling the sequences while holding the scoring function fixed. What validates such a claim is an independent reimplementation and an external criterion, and we provide both. Every deterministic quantity was recomputed in two independent base R implementations written from the definitions and agreeing with the Python pipeline on 566 and 2,232 fields with no disagreements, and the stochastic quantities agree within Monte Carlo error. As an external criterion we assessed whether windows selected by each score recover regions covered by curated experimental records in the Immune Epitope Database, against a null that preserves coverage fraction and block structure. The manuscript states plainly what that criterion can and cannot support, including the dependence of the peptide mapping step on conservation itself, and we draw only the negative conclusion it licenses: the epitope evidence does not select among the scores.",

  "On scope we are deliberately conservative. This work concerns selection procedures and methodology. It identifies no vaccine candidate, and nothing in it suggests that any peptide is immunogenic, protective or safe. Existing vaccines remain the established intervention for every pathogen in the panel, and where measles appears as a worked example we note that resurgence in the Americas reflects coverage gaps, which no computational platform addresses.",

  "The analysis is deposited in full: the curated sequence data with checksums, the Python pipeline, both base R reimplementations with their executed verification output, every result file, the figure scripts, a SHA-256 manifest of all deposited files, and the complete adversarial defect register, which records the defects found during preparation, the quantities that were withdrawn as a result, and the tests that were run and found clean. The deposit is archived at Zenodo under DOI [ZENODO DOI] and mirrored on GitHub. A reader can reproduce every number in the tables and figures from the deposit, and verify the deterministic quantities independently in base R with no packages installed.",

  "Two disclosures. Authors Mar\u00eda Teresa Hern\u00e1ndez-Huerta and H\u00e9ctor A. Cabrera-Fuentes were editorial board members of Frontiers at the time of submission; this had no bearing on the preparation of this manuscript and we ask that it be handled independently of us. Separately, and as the Acknowledgments record in the form the journal requires, a large language model was used to write and revise the analysis code, to execute the audits recorded in the defect register, and to draft and revise the text. All analyses were re-executed and all numerical results were verified by the authors against the deposited result files, and the authors take full responsibility for the content.",

  "The manuscript is original, has not been published elsewhere, and is not under consideration by another journal. All authors have read and approved the submitted version and declare no competing financial or commercial interests. This work was supported by Tecnol\u00f3gico Nacional de M\u00e9xico through research grant 26554.26-P.",

  "We would be glad to suggest reviewers with expertise in immunoinformatics benchmarking, rank aggregation and tie-aware evaluation should that be useful.",

  "Yours sincerely,",
  "H\u00e9ctor A. Cabrera-Fuentes, on behalf of all authors",
  "Divisi\u00f3n de Estudios de Posgrado e Investigaci\u00f3n, Tecnol\u00f3gico Nacional de M\u00e9xico, Instituto Tecnol\u00f3gico de Tijuana, Baja California, Mexico",
  "hector.cabrera@tectijuana.edu.mx | ORCID 0000-0002-8502-7098"
 ]
};
