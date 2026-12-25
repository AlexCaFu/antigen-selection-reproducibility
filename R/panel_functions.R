## panel_functions.R
## Independent base-R reimplementation of the tie-aware panel analysis.
## No packages are used beyond those shipped with R (base, stats, utils).
##
## Scope. This file reimplements, for every antigen in the panel, the
## quantities that are deterministic given the sequence set: sample size,
## reference length, number of distinct sequences, invariant fraction, mean
## per-position Shannon entropy, window count, distinct score fraction,
## number of windows tied with the best, score-equivalence tier size, and
## Kendall tau-b between two score vectors. It also reimplements the
## bootstrap and the matched-n subsampling, but those draw from R's own
## generator, so they agree with the Python results only to within Monte
## Carlo error, not exactly. The comparison script states which class each
## quantity falls in and applies the matching tolerance.

AA <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
EPS <- 1e-12
K_TIER <- 20
MIN_LEN <- 200
MIN_N <- 100
MATCH_N <- 1000

open_lines <- function(path) {
  ## Accept plain or gzip-compressed input. The deposit ships .fasta.gz,
  ## and an earlier version of this reader took plain text only.
  if (grepl("\\.gz$", path)) {
    con <- gzfile(path, "rt"); on.exit(close(con)); readLines(con, warn = FALSE)
  } else readLines(path, warn = FALSE)
}

read_fasta <- function(path) {
  ln <- open_lines(path)
  hdr <- grepl("^>", ln)
  if (!any(hdr)) return(character(0))
  grp <- cumsum(hdr)
  body <- ln[!hdr]
  gb <- grp[!hdr]
  seqs <- vapply(split(body, gb), function(x) paste0(trimws(x), collapse = ""), character(1))
  unname(seqs[nzchar(seqs)])
}

read_tsv_seqs <- function(path) {
  ln <- open_lines(path)
  ln <- ln[nzchar(ln)]
  vapply(strsplit(ln, "\t", fixed = TRUE), function(p) p[3], character(1))
}

## Sequence set -> integer matrix, applying the same inclusion rule as the
## Python pipeline: keep sequences at the modal length of the first record
## that contain only the twenty standard residues.
encode_set <- function(seqs) {
  if (!length(seqs)) return(NULL)
  L <- nchar(seqs[1])
  keep <- nchar(seqs) == L & !grepl("[^ACDEFGHIKLMNPQRSTVWY]", seqs)
  seqs <- seqs[keep]
  if (!length(seqs)) return(NULL)
  ch <- do.call(rbind, strsplit(seqs, "", fixed = TRUE))
  X <- matrix(match(ch, AA), nrow = nrow(ch), ncol = ncol(ch))
  storage.mode(X) <- "integer"
  X
}

## Per-position counts of each residue. Returns an L x 20 integer matrix.
pos_counts <- function(X) {
  L <- ncol(X)
  out <- matrix(0L, nrow = L, ncol = 20L)
  for (j in seq_len(L)) out[j, ] <- tabulate(X[, j], nbins = 20L)
  out
}

modal_freq <- function(X) {
  n <- nrow(X)
  cnt <- pos_counts(X)
  apply(cnt, 1L, max) / n
}

mean_entropy_bits <- function(X) {
  n <- nrow(X)
  p <- pos_counts(X) / n
  h <- ifelse(p > 0, -p * log2(p), 0)
  mean(rowSums(h))
}

n_unique_rows <- function(X) {
  length(unique(apply(X, 1L, paste0, collapse = ",")))
}

## Mean of mf over every window of width w. Matches the Python cumulative-sum
## formulation exactly, including the window count L - w + 1.
window_scores <- function(mf, w) {
  cs <- c(0, cumsum(mf))
  n <- length(mf)
  (cs[(w + 1):(n + 1)] - cs[1:(n - w + 1)]) / w
}

## Score-equivalence tier: every window scoring at least as well as the k-th
## best. Invariant to tie-breaking, unlike a nominal top-k list.
tier <- function(s, k = K_TIER) {
  thr <- sort(s, decreasing = TRUE)[k]
  which(s >= thr - EPS)
}

jaccard <- function(a, b) {
  u <- length(union(a, b))
  if (u == 0L) return(1)
  length(intersect(a, b)) / u
}

distinct_score_fraction <- function(s) {
  length(unique(round(s, 12))) / length(s)
}

n_tied_with_best <- function(s) sum(s >= max(s) - EPS)

## Kendall tau-b on the scores themselves. stats::cor with method "kendall"
## applies the tie correction, which is the reason scores rather than
## tie-broken rank positions are passed in.
tau_b <- function(x, y) stats::cor(x, y, method = "kendall")

## Deterministic summary for one encoded set.
deterministic_summary <- function(X, widths = c(9L, 15L)) {
  n <- nrow(X); L <- ncol(X)
  mf <- modal_freq(X)
  res <- list(n = n, L = L,
              n_unique = n_unique_rows(X),
              invariant_pct = round(100 * mean(mf >= 1), 2),
              mean_entropy_bits = round(mean_entropy_bits(X), 4))
  for (w in widths) {
    s <- window_scores(mf, w)
    res[[paste0("window_", w)]] <- list(
      n_windows = length(s),
      distinct_score_fraction = round(distinct_score_fraction(s), 4),
      n_tied_with_best = as.integer(n_tied_with_best(s)),
      tier_size = length(tier(s)))
  }
  res
}

## One bootstrap replicate of the modal-frequency vector.
boot_modal_freq <- function(X) {
  n <- nrow(X)
  modal_freq(X[sample.int(n, n, replace = TRUE), , drop = FALSE])
}

## Bootstrap tier Jaccard and tau-b for one encoded set.
bootstrap_stability <- function(X, w, B = 1000L, tau_B = 200L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  mf <- modal_freq(X)
  s <- window_scores(mf, w)
  T0 <- tier(s)
  js <- numeric(B); tb <- numeric(0)
  for (b in seq_len(B)) {
    sb <- window_scores(boot_modal_freq(X), w)
    js[b] <- jaccard(T0, tier(sb))
    if (b <= tau_B) tb <- c(tb, tau_b(s, sb))
  }
  list(tier_jaccard_mean = mean(js),
       tier_jaccard_ci95 = unname(quantile(js, c(0.025, 0.975))),
       tau_b_mean = mean(tb), B = B, tau_B = length(tb))
}

## Across-draw variance of the matched-n analysis: S independent subsamples
## of MATCH_N sequences, each with its own bootstrap.
matched_subsample_variance <- function(X, w, S = 30L, B = 500L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- nrow(X)
  if (n < MATCH_N) return(NULL)
  js <- numeric(S)
  for (d in seq_len(S)) {
    Y <- X[sample.int(n, MATCH_N, replace = FALSE), , drop = FALSE]
    mfy <- modal_freq(Y); sy <- window_scores(mfy, w); Ty <- tier(sy)
    jj <- numeric(B)
    for (b in seq_len(B)) jj[b] <- jaccard(Ty, tier(window_scores(boot_modal_freq(Y), w)))
    js[d] <- mean(jj)
  }
  list(across_draws_mean = mean(js),
       across_draws_sd = sd(js),
       across_draws_ci95 = unname(quantile(js, c(0.025, 0.975))),
       across_draws_min = min(js), across_draws_max = max(js), S = S, B = B)
}

## ---------------------------------------------------------------------------
## Exact integer formulation.
##
## Every position of a given sequence set shares the denominator n, so the
## modal frequency at position j is an integer count over n and the mean modal
## frequency over a window of width w is (sum of counts over the window) over
## (w * n). Comparing the integer numerators settles ties, the distinct-score
## count and the tier membership exactly, with no tolerance and no dependence
## on the order in which a floating-point sum is accumulated.

modal_counts <- function(X) {
  L <- ncol(X)
  out <- numeric(L)                      # float64 is exact at these magnitudes
  for (j in seq_len(L)) out[j] <- max(tabulate(X[, j], nbins = 20L))
  out
}

window_numerators <- function(m, w) {
  cs <- c(0, cumsum(m))
  nn <- length(m)
  cs[(w + 1):(nn + 1)] - cs[1:(nn - w + 1)]
}

tier_exact <- function(N, k = K_TIER) {
  thr <- sort(N, decreasing = TRUE)[k]
  which(N >= thr)
}

distinct_score_fraction_exact <- function(N) length(unique(N)) / length(N)
n_tied_with_best_exact <- function(N) sum(N == max(N))

deterministic_summary_exact <- function(X, widths = c(9L, 15L)) {
  n <- nrow(X); L <- ncol(X)
  m <- modal_counts(X)
  cnt <- pos_counts(X)
  p <- cnt / n
  h <- ifelse(p > 0, -p * log2(p), 0)
  res <- list(n = n, L = L,
              n_unique = n_unique_rows(X),
              invariant_pct = round(100 * mean(m == n), 2),
              mean_entropy_bits = round(mean(rowSums(h)), 4))
  for (w in widths) {
    N <- window_numerators(m, w)
    res[[paste0("window_", w)]] <- list(
      n_windows = length(N),
      score_denominator = w * n,
      distinct_score_fraction = round(distinct_score_fraction_exact(N), 6),
      n_distinct_scores = length(unique(N)),
      n_tied_with_best = as.integer(n_tied_with_best_exact(N)),
      tier_size = length(tier_exact(N)))
  }
  res
}

## Bootstrap in the exact formulation. Multiplicities are integers, so the
## bootstrap numerators are integers too.
boot_modal_counts_once <- function(X) {
  n <- nrow(X)
  modal_counts(X[sample.int(n, n, replace = TRUE), , drop = FALSE])
}

bootstrap_stability_exact <- function(X, w, B = 1000L, tau_B = 200L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  m <- modal_counts(X)
  N <- window_numerators(m, w)
  T0 <- tier_exact(N)
  js <- numeric(B); tb <- numeric(0)
  for (b in seq_len(B)) {
    Nb <- window_numerators(boot_modal_counts_once(X), w)
    js[b] <- jaccard(T0, tier_exact(Nb))
    if (b <= tau_B) tb <- c(tb, tau_b(N, Nb))
  }
  list(tier_jaccard_mean = mean(js),
       tier_jaccard_ci95 = unname(quantile(js, c(0.025, 0.975))),
       tau_b_mean = mean(tb), B = B, tau_B = length(tb))
}
