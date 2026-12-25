## PharmaVac: stability of conservation-based window ranking in measles H and F
## Shared functions. Base R only. v2, 2026-11-18 (tie-aware; see AUDIT.md).
## No em dashes in this file.

AA <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
EPS <- 1e-12

read_seqs <- function(path) {
  x <- readLines(path)
  p <- strsplit(x, "\t", fixed = TRUE)
  sq <- vapply(p, `[`, character(1), 3)
  L <- nchar(sq[1])
  list(accession = vapply(p, `[`, character(1), 1),
       genotype  = vapply(p, `[`, character(1), 2),
       X = matrix(match(unlist(strsplit(sq, "")), AA), ncol = L, byrow = TRUE),
       n = length(sq), L = L)
}

pos_counts <- function(X, rows = NULL) {
  if (!is.null(rows)) X <- X[rows, , drop = FALSE]
  apply(X, 2, function(col) tabulate(col, nbins = 20))      # 20 x L
}
modal_freq   <- function(cnt, ntot) apply(cnt, 2, max) / ntot
shannon_bits <- function(cnt, ntot) {
  p <- cnt / ntot
  apply(p, 2, function(v) { v <- v[v > 0]; -sum(v * log2(v)) })
}
window_scores <- function(mf, w) {
  cs <- c(0, cumsum(mf)); (cs[(w + 1):length(cs)] - cs[1:(length(cs) - w)]) / w
}

## Score-equivalence tier: every window scoring at least as well as the k-th
## best. Invariant to how ties are broken, unlike a top-k list.
tier <- function(s, k = 20) {
  thr <- sort(s, decreasing = TRUE)[k]
  which(s >= thr - EPS)
}
jaccard <- function(a, b) {
  if (length(a) == 0 && length(b) == 0) return(1)
  length(intersect(a, b)) / length(union(a, b))
}
## Kendall tau-b on scores, which handles ties correctly. Do not compute tau on
## tie-broken ranks: that was defect 2 in AUDIT.md.
kendall_b <- function(a, b) suppressWarnings(cor(a, b, method = "kendall"))

onehot_pos <- function(col) {
  M <- matrix(0, nrow = length(col), ncol = 20)
  M[cbind(seq_along(col), col)] <- 1; M
}
