## verify_multiscore.R
## An independent base R implementation of the five-score analysis, written to
## check the quantities that Table 3 and Figure 5 of the manuscript report.
##
## Why this file exists. The earlier R verifier covered the modal frequency
## pipeline only: the deterministic panel quantities and the tier Jaccard
## bootstrap. The manuscript's five-score table reports rbo_self_baseline,
## the degeneracy gap and rbo_bootstrap_mean, and no R code implemented
## rank-biased overlap at all, so those values had never been computed outside
## Python. This file closes that gap.
##
## What is compared and how. The deterministic quantities are compared exactly
## for the two integer scores and, for the three logarithmic scores, after the
## same canonicalization at 1e-12 that the Python pipeline applies. The
## bootstrap mean is stochastic and is compared against an interval given by
## its Monte Carlo standard error, not against a point.
##
## No R packages are used.

args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) > 0) args[1] else "."
BOOT_B  <- if (length(args) > 1) as.integer(args[2]) else 0L
BOOT_AG <- if (length(args) > 2) strsplit(args[3], ",")[[1]] else
             c("Measles_H", "Measles_F", "VZV_gE", "SARSCoV2_N")
setwd(ROOT)
source(file.path("R", "panel_functions.R"))

PERS <- 0.95; MAXD <- 400L; TOL <- 1e-12; KT <- 20L; LOG20 <- log2(20)

read_json_file <- function(p) {
  e <- new.env(); sys.source(file.path("R", "json_min.R"), envir = e)
  e$json_parse(paste(readLines(p, warn = FALSE), collapse = "\n"))
}

## A reader for the deposited 20 by 20 int64 NumPy array, in base R. The upper
## four bytes of each value are sign extension at this magnitude, so the low
## four bytes read as a signed 32 bit integer give the value.
read_npy_int <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  magic <- readBin(con, "raw", 6L)
  stopifnot(identical(as.integer(magic[2:6]), c(78L, 85L, 77L, 80L, 89L)))  # NUMPY
  readBin(con, "raw", 2L)                                   # version
  hlen <- readBin(con, "integer", 1L, size = 2L, signed = FALSE)
  hdr  <- rawToChar(readBin(con, "raw", hlen))
  stopifnot(grepl("<i8", hdr, fixed = TRUE), grepl("(20, 20)", hdr, fixed = TRUE))
  raw8 <- readBin(con, "raw", 20L * 20L * 8L)
  idx  <- seq(1L, length(raw8), by = 8L)
  vals <- vapply(idx, function(i)
    readBin(raw8[i:(i + 3L)], "integer", 1L, size = 4L, endian = "little"), integer(1))
  matrix(vals, nrow = 20L, ncol = 20L, byrow = TRUE)
}

## Per-position value of each score. C is an L by 20 integer count matrix.
pos_values <- function(C, bg, BL) {
  n  <- rowSums(C)
  P  <- C / n
  lp <- ifelse(P > 0, log2(pmax(P, 1e-300)), 0)
  H  <- -rowSums(P * lp)
  kl <- rowSums(ifelse(P > 0, P * (lp - rep(log2(bg), each = nrow(P))), 0))
  M  <- 0.5 * (P + rep(bg, each = nrow(P)))
  lm <- ifelse(M > 0, log2(pmax(M, 1e-300)), 0)
  d1 <- rowSums(ifelse(P > 0, P * (lp - lm), 0))
  d2 <- rowSums(rep(bg, each = nrow(P)) * (rep(log2(bg), each = nrow(P)) - lm))
  modal <- apply(C, 1, max)
  sp    <- rowSums((C %*% BL) * C)                 # includes a == b, counts a != b twice
  dg    <- as.vector(C %*% diag(BL))
  list(modal   = modal,
       shannon = 1 - H / LOG20,
       relent  = kl,
       jsd     = 0.5 * d1 + 0.5 * d2,
       blosum  = (sp - dg) / 2)                    # unordered pairs, integer valued
}

winsum <- function(v, w) {
  cs <- c(0, cumsum(v)); nn <- length(v)
  cs[(w + 1):(nn + 1)] - cs[1:(nn - w + 1)]
}

## Integer canonical score. Exact for an integer valued score, single linkage
## grouping at TOL for a logarithmic one. Monotone, so the order is preserved.
canon <- function(v, integral) {
  if (integral) return(round(v))
  o <- order(v, method = "radix"); s <- v[o]
  g <- integer(length(v)); gid <- 0L
  if (length(s) > 1L) {
    step <- as.integer((s[-1] - s[-length(s)]) > TOL)
    g <- c(0L, cumsum(step))
  }
  out <- integer(length(v)); out[o] <- g; out
}

tier_k <- function(N, k = KT) which(N >= sort(N, decreasing = TRUE)[k])
jacc   <- function(a, b) {
  u <- length(union(a, b)); if (u == 0L) return(1)
  length(intersect(a, b)) / u
}

## Expected rank-biased overlap under uniform tie breaking, closed form.
## At depth d the inclusion probability of an item is one when its score beats
## the d-th largest, and (d - G) / m shared equally among the m items that tie
## with it, where G items strictly beat it.
incl_matrix <- function(sv, D) {
  n <- length(sv); ss <- sort(sv, decreasing = TRUE)
  out <- matrix(0, nrow = D, ncol = n)
  for (d in seq_len(D)) {
    v <- ss[d]; gt <- sv > v; eq <- sv == v
    G <- sum(gt); m <- sum(eq)
    p <- numeric(n); p[gt] <- 1
    if (m > 0L) p[eq] <- max(0, min(1, (d - G) / m))
    out[d, ] <- p
  }
  out
}
rbo_expected <- function(a, b = NULL, p = PERS) {
  n <- length(a); D <- min(n, MAXD); d <- seq_len(D)
  IA <- incl_matrix(a, D)
  A  <- if (is.null(b)) rowSums(IA * IA) / d else rowSums(IA * incl_matrix(b, D)) / d
  w  <- (1 - p) * p^(d - 1)
  sum(w * A) + p^D
}

boot_counts_once <- function(X) {
  n <- nrow(X); L <- ncol(X)
  ii <- sample.int(n, n, replace = TRUE); Y <- X[ii, , drop = FALSE]
  out <- matrix(0L, nrow = L, ncol = 20L)
  for (j in seq_len(L)) out[j, ] <- tabulate(Y[, j], nbins = 20L)
  out
}

## ------------------------------------------------------------------ inputs
cat("Independent base R check of the five-score analysis\n")
cat("R version:", R.version.string, "\n\n")

BL <- read_npy_int(file.path("results", "blosum62_submatrix.npy"))
stopifnot(isTRUE(all.equal(BL, t(BL))))
known <- list(c(1, 1, 4), c(2, 2, 9), c(19, 19, 11), c(20, 20, 7),
              c(3, 4, 2), c(5, 20, 3), c(8, 10, 2), c(9, 15, 2), c(1, 19, -3))
bad <- Filter(function(z) BL[z[1], z[2]] != z[3], known)
cat(sprintf("%-7s %-52s %s\n", if (length(bad) == 0) "PASS" else "FAIL",
            "deposited BLOSUM62 matches known entries",
            sprintf("%d of %d checked entries agree, matrix symmetric",
                    length(known) - length(bad), length(known))))

bg <- unlist(read_json_file(file.path("results", "panel_background.json"))$frequencies)
MS <- read_json_file(file.path("results", "multiscore.json"))

tg <- list()
for (fn in sort(list.files(file.path("data", "panel"), pattern = "\\.fasta(\\.gz)?$")))
  tg[[sub("\\.fasta(\\.gz)?$", "", fn)]] <-
    list(path = file.path("data", "panel", fn), kind = "fasta")
tg[["Measles_H"]] <- list(path = file.path("results", "seqs_H.txt"), kind = "tsv")
tg[["Measles_F"]] <- list(path = file.path("results", "seqs_F.txt"), kind = "tsv")
if (length(tg) == 0L) stop("no sequence file found under data/panel")

SCORES   <- c("modal", "shannon", "relent", "jsd", "blosum")
INTEGRAL <- c(modal = TRUE, shannon = FALSE, relent = FALSE, jsd = FALSE, blosum = TRUE)
DET <- c("n_windows", "distinct_score_fraction", "n_distinct_scores",
         "n_tied_with_best", "tier_size", "rbo_self_baseline", "degeneracy_gap")

cmp <- 0L; dis <- 0L; rows <- list()
for (nm in names(tg)) {
  rec <- MS[[nm]]
  if (is.null(rec) || isTRUE(rec$excluded)) next
  sq <- if (tg[[nm]]$kind == "fasta") read_fasta(tg[[nm]]$path) else read_tsv_seqs(tg[[nm]]$path)
  X <- encode_set(sq); if (is.null(X)) next
  C <- pos_counts(X); V <- pos_values(C, bg, BL)
  cmp <- cmp + 2L
  if (nrow(X) != rec$n) { dis <- dis + 1L; rows[[length(rows)+1]] <- c(nm,"-","-","n",rec$n,nrow(X)) }
  if (ncol(X) != rec$L) { dis <- dis + 1L; rows[[length(rows)+1]] <- c(nm,"-","-","L",rec$L,ncol(X)) }
  for (sc in SCORES) for (w in c(9L, 15L)) {
    N <- canon(winsum(V[[sc]], w), INTEGRAL[[sc]])
    nW <- length(N); Tr <- tier_k(N)
    base <- rbo_expected(as.numeric(N))
    got <- list(n_windows = nW,
                distinct_score_fraction = round(length(unique(N)) / nW, 6),
                n_distinct_scores = length(unique(N)),
                n_tied_with_best = sum(N == max(N)),
                tier_size = length(Tr),
                rbo_self_baseline = round(base, 4),
                degeneracy_gap = round(1 - base, 4))
    want <- rec$scores[[sc]][[paste0("window_", w)]]
    for (f in DET) {
      cmp <- cmp + 1L
      if (!isTRUE(all.equal(as.numeric(want[[f]]), as.numeric(got[[f]]), tolerance = 0))) {
        dis <- dis + 1L
        rows[[length(rows)+1]] <- c(nm, sc, paste0("w", w), f, want[[f]], got[[f]])
      }
    }
  }
  cat("."); flush.console()
}
cat("\n\n")
cat(sprintf("%-7s %-52s %s\n", if (dis == 0L) "PASS" else "FAIL",
            "five-score deterministic fields, Python against base R",
            sprintf("%d fields compared, %d disagreements", cmp, dis)))
if (length(rows)) {
  cat("\n  disagreements:\n")
  for (r in rows[seq_len(min(25L, length(rows)))])
    cat(sprintf("   %-16s %-8s %-4s %-26s python=%s  R=%s\n",
                r[1], r[2], r[3], r[4], r[5], r[6]))
}

## ------------------------------------------------- bootstrap, within MC error
if (BOOT_B > 0L) {
  cat(sprintf("\nBootstrap rank-biased overlap, %d resamples, compared within Monte Carlo error\n", BOOT_B))
  cat(sprintf("%-16s %-8s %-4s %9s %9s %9s %9s\n",
              "antigen", "score", "w", "R", "python", "diff", "R_mcse"))
  for (nm in BOOT_AG) {
    rec <- MS[[nm]]; if (is.null(rec) || isTRUE(rec$excluded)) next
    sq <- if (tg[[nm]]$kind == "fasta") read_fasta(tg[[nm]]$path) else read_tsv_seqs(tg[[nm]]$path)
    X <- encode_set(sq); if (is.null(X)) next
    for (sc in SCORES) for (w in c(9L, 15L)) {
      set.seed(20261223L + w)
      N0 <- canon(winsum(pos_values(pos_counts(X), bg, BL)[[sc]], w), INTEGRAL[[sc]])
      rb <- numeric(BOOT_B)
      for (b in seq_len(BOOT_B)) {
        Ni <- canon(winsum(pos_values(boot_counts_once(X), bg, BL)[[sc]], w), INTEGRAL[[sc]])
        rb[b] <- rbo_expected(as.numeric(N0), as.numeric(Ni))
      }
      py <- rec$scores[[sc]][[paste0("window_", w)]]$rbo_bootstrap_mean
      cat(sprintf("%-16s %-8s %-4d %9.4f %9.4f %+9.4f %9.4f\n",
                  nm, sc, w, mean(rb), py, mean(rb) - py, sd(rb) / sqrt(BOOT_B)))
      flush.console()
    }
  }
}
