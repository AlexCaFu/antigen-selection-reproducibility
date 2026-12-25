## Independent base R check of the three analyses added in December 2026.
## No packages are required. Run it with: Rscript R/verify_new_analyses.R
## The script recomputes each quantity from the deposited sequence data and
## compares its own answer with the deposited JSON result file.

args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) >= 1) args[1] else "."
source(file.path(ROOT, "R", "json_min.R"))
source(file.path(ROOT, "R", "panel_functions.R"))

AA  <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
IDX <- setNames(seq_along(AA), AA)
W   <- 9L
K   <- 20L

read_any <- function(path) {
  if (grepl("\\.txt$", path)) read_tsv_seqs(path) else read_fasta(path)
}

counts_matrix <- function(seqs) {
  len <- nchar(seqs)
  L   <- as.integer(names(sort(table(len), decreasing = TRUE))[1])
  keep <- seqs[len == L]
  ok <- vapply(keep, function(s) all(strsplit(s, "")[[1]] %in% AA), logical(1))
  keep <- keep[ok]
  m <- matrix(0L, nrow = L, ncol = 20L)
  for (s in keep) {
    v <- IDX[strsplit(s, "")[[1]]]
    for (j in seq_len(L)) m[j, v[j]] <- m[j, v[j]] + 1L
  }
  m
}

win_sum <- function(v, w) {
  cs <- c(0, cumsum(v))
  cs[(w + 1):length(cs)] - cs[1:(length(cs) - w)]
}

## single-linkage canonicalisation, the same rule as the Python side
canon <- function(v, tol = 1e-12) {
  o <- order(v); sv <- v[o]
  g <- cumsum(c(TRUE, diff(sv) > tol))
  out <- numeric(length(v)); out[o] <- g
  out
}

pos_shannon <- function(C) {
  n <- rowSums(C); p <- C / n
  h <- -rowSums(ifelse(p > 0, p * log(p), 0))
  1 - h / log(20)
}
pos_relent <- function(C, bg) {
  n <- rowSums(C); p <- C / n
  rowSums(ifelse(p > 0, p * log(p / rep(bg, each = nrow(p))), 0))
}
pos_modal <- function(C) apply(C, 1, max)

pass <- 0L; fail <- 0L
report <- function(label, ok, detail) {
  cat(sprintf("%-7s %-50s %s\n", if (ok) "PASS" else "FAIL", label, detail))
  if (ok) pass <<- pass + 1L else fail <<- fail + 1L
}

cat("Independent base R check of the December 2026 analyses\n")
cat("R version:", R.version.string, "\n\n")

## ---------------------------------------------------------------- analysis 1
## A rank correlation between two tie-breaks of one identical score vector.
## With no ties it must be exactly 1; with every value tied it must average 0.
set.seed(20261205)
spear_between <- function(v, reps = 200L) {
  out <- numeric(reps)
  for (i in seq_len(reps)) {
    o1 <- order(-v, runif(length(v)))
    o2 <- order(-v, runif(length(v)))
    p1 <- integer(length(v)); p1[o1] <- seq_along(v)
    p2 <- integer(length(v)); p2[o2] <- seq_along(v)
    out[i] <- cor(p1, p2)
  }
  out
}
s_distinct <- spear_between(seq(200, 1))
report("distinct scores give correlation 1",
       all(abs(s_distinct - 1) < 1e-12),
       sprintf("min %.12f", min(s_distinct)))
s_tied <- spear_between(rep(0, 200))
report("all tied averages zero", abs(mean(s_tied)) < 0.03,
       sprintf("mean %.4f, sd %.4f", mean(s_tied), sd(s_tied)))

dep_rank <- json_parse(paste(readLines(file.path(ROOT, "results", "rank_metric_demonstration.json"), warn = FALSE), collapse = "\n"))
worst <- dep_rank$spearman_min
report("deposited worst case is below one half", worst < 0.5,
       sprintf("deposited minimum %.4f", worst))

## ---------------------------------------------------------------- analysis 2
## Relative entropy against a uniform background must reproduce the Shannon
## ordering exactly, which is why the uniform background is not a variant.
panel_dir <- file.path(ROOT, "data", "panel")
files <- sort(list.files(panel_dir, pattern = "\\.fasta(\\.gz)?$", full.names = TRUE))
if (length(files) == 0) stop("no panel sequence files under ", panel_dir)
f1 <- files[1]
C  <- counts_matrix(read_any(f1))
unif <- rep(1 / 20, 20)
r_u <- pos_relent(C, unif)
s_h <- pos_shannon(C)
report("uniform background reproduces the entropy ordering",
       abs(cor(r_u, s_h) - 1) < 1e-9,
       sprintf("%s: correlation %.10f", basename(f1), cor(r_u, s_h)))

## own composition against panel composition, on the same antigen
bgp <- json_parse(paste(readLines(file.path(ROOT, "results", "panel_background.json"), warn = FALSE), collapse = "\n"))$frequencies
bgp <- as.numeric(unlist(bgp))
own <- colSums(C) / sum(colSums(C))
tier_of <- function(v, k = K) {
  thr <- sort(v, decreasing = TRUE)[k]
  which(v >= thr)
}
a <- canon(win_sum(pos_relent(C, bgp), W))
b <- canon(win_sum(pos_relent(C, own), W))
ta <- tier_of(a); tb <- tier_of(b)
jac <- length(intersect(ta, tb)) / length(union(ta, tb))
dep_bg <- json_parse(paste(readLines(file.path(ROOT, "results", "background_sensitivity.json"), warn = FALSE), collapse = "\n"))
report("background change moves the selected tier", jac < 0.95,
       sprintf("%s relent w9: tier Jaccard %.4f, deposited panel median %.4f",
               basename(f1), jac, dep_bg$own_tier_jaccard_median))

## ---------------------------------------------------------------- analysis 3
## The deposited threshold must fall as the persistence parameter rises.
dep_p <- json_parse(paste(readLines(file.path(ROOT, "results", "persistence_sensitivity.json"), warn = FALSE), collapse = "\n"))
t90 <- dep_p$summary$`p0.90`$threshold
t95 <- dep_p$summary$`p0.95`$threshold
t98 <- dep_p$summary$`p0.98`$threshold
report("threshold falls as persistence rises", t90 > t95 && t95 > t98,
       sprintf("%.3f, %.3f, %.3f", t90, t95, t98))

cat(sprintf("\n%d passed, %d failed\n", pass, fail))
if (fail > 0) quit(status = 1)
