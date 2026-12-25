## crosscheck_bootstrap.R
## The bootstrap quantities cannot agree exactly between implementations,
## because R and NumPy draw from different generators. This script runs the
## base-R bootstrap with R's own seeds and reports the difference against the
## deposited Python value together with the Monte Carlo standard error of the
## R estimate, so the comparison is against an interval rather than a point.
args <- commandArgs(trailingOnly = TRUE)
DATA <- args[1]; MEAS <- args[2]; JSON <- args[3]; B <- as.integer(args[4])
which_ag <- if (length(args) > 4) strsplit(args[5], ",")[[1]] else NULL
source(file.path("R", "panel_functions.R"))
source_json <- function(p) {
  txt <- paste0(readLines(p, warn = FALSE), collapse = "")
  e <- new.env(); sys.source(file.path("R", "json_min.R"), envir = e)
  e$json_parse(txt)
}
py <- source_json(JSON)
tg <- list()
for (fn in sort(list.files(DATA, pattern = "\\.fasta(\\.gz)?$")))
  tg[[sub("\\.fasta(\\.gz)?$", "", fn)]] <- list(path = file.path(DATA, fn), kind = "fasta")
tg[["Measles_H"]] <- list(path = file.path(MEAS, "seqs_H.txt"), kind = "tsv")
tg[["Measles_F"]] <- list(path = file.path(MEAS, "seqs_F.txt"), kind = "tsv")
nms <- if (is.null(which_ag)) names(tg) else which_ag
cat(sprintf("%-16s %-4s %8s %8s %8s %9s\n", "antigen", "w", "R", "python", "diff", "R_mcse"))
for (nm in nms) {
  if (is.null(tg[[nm]]) || is.null(py[[nm]]) || isTRUE(py[[nm]]$excluded)) next
  sq <- if (tg[[nm]]$kind == "fasta") read_fasta(tg[[nm]]$path) else read_tsv_seqs(tg[[nm]]$path)
  X <- encode_set(sq); if (is.null(X)) next
  for (w in c(9L, 15L)) {
    set.seed(20261119L + w)
    m <- modal_counts(X); N <- window_numerators(m, w); T0 <- tier_exact(N)
    js <- numeric(B)
    for (b in seq_len(B)) js[b] <- jaccard(T0, tier_exact(window_numerators(boot_modal_counts_once(X), w)))
    rj <- mean(js); mcse <- sd(js) / sqrt(B)
    pj <- py[[nm]]$full[[paste0("window_", w)]]$tier_jaccard_bootstrap_mean
    cat(sprintf("%-16s %-4d %8.4f %8.4f %+8.4f %9.4f\n", nm, w, rj, pj, rj - pj, mcse))
    flush.console()
  }
}
