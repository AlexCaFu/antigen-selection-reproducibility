## =====================================================================
## PharmaVac: reproduce every reported value.
## v2, 2026-11-18. Tie-aware metrics throughout; see AUDIT.md for why.
##
## HOW TO RUN
##   1. Set DEPOSIT below to the folder holding results/ and R/.
##   2. Paste this whole file into the R console.
##   3. Deterministic values reproduce exactly: entropy, modal frequency,
##      window scores, tie structure, the full-data tier, the genotype
##      comparisons and the unique-sequence comparison.
##      Bootstrap and subsampling values reproduce within Monte Carlo error,
##      because R and NumPy use different random number generators.
## Runtime: roughly 5 to 12 minutes on a current Mac.
## =====================================================================

DEPOSIT <- "~/Desktop/pharmavac-measles-ranking"      ## <<< EDIT THIS LINE

DEPOSIT <- path.expand(DEPOSIT)
source(file.path(DEPOSIT, "R", "functions.R"))
RES <- file.path(DEPOSIT, "results")
OUT <- file.path(DEPOSIT, "results_R"); dir.create(OUT, showWarnings = FALSE)

set.seed(42)
B <- 1000; NSUB <- 100; K <- 20
WINDOWS <- c(9, 15)
SUBSIZES <- c(10, 25, 50, 100, 250, 500, 1000, 2000)
GENOS <- c("D8", "B3", "H1", "D4")
summary_rows <- list()

for (prot in c("H", "F")) {
  cat("\n==================  ", prot, "  ==================\n", sep = "")
  dat <- read_seqs(file.path(RES, paste0("seqs_", prot, ".txt")))
  X <- dat$X; n <- dat$n; L <- dat$L; gt <- dat$genotype
  cnt <- pos_counts(X); mf <- modal_freq(cnt, n); ent <- shannon_bits(cnt, n)

  cat("n sequences         :", n, "\n")
  cat("length              :", L, "\n")
  cat("unique sequences    :", nrow(unique(X)), "\n")
  cat("invariant positions :", sum(mf >= 1),
      sprintf("(%.2f%%)", 100 * sum(mf >= 1) / L), "\n")
  cat("mean entropy (bits) :", sprintf("%.4f", mean(ent)), "\n")
  cat("median entropy      :", sprintf("%.4f", median(ent)), "\n")
  cat("positions > 0.5 bits:", sum(ent > 0.5), "\n")
  cat("genotype assigned   :", sum(gt != "unassigned"),
      sprintf("(%.1f%%)", 100 * mean(gt != "unassigned")), "\n")

  write.csv(data.frame(position = seq_len(L), shannon_entropy_bits = ent,
                       modal_residue_frequency = mf),
            file.path(OUT, paste0("entropy_", prot, ".csv")), row.names = FALSE)

  ## bootstrap modal frequencies, computed once per protein
  cat("computing bootstrap modal frequencies, this is the slow step ...\n")
  W <- matrix(0, nrow = B, ncol = n)
  for (b in seq_len(B)) W[b, ] <- tabulate(sample.int(n, n, replace = TRUE), nbins = n)
  mf_b <- matrix(0, nrow = B, ncol = L)
  for (j in seq_len(L)) {
    cb <- W %*% onehot_pos(X[, j])
    mf_b[, j] <- apply(cb, 1, max) / n
  }

  for (w in WINDOWS) {
    s <- window_scores(mf, w); nW <- length(s); Tf <- tier(s, K)
    top <- sort(s, decreasing = TRUE)
    cat(sprintf("\n-- window %d: %d windows; %d distinct scores; tier at k=%d has %d windows;\n",
                w, nW, length(unique(round(s, 12))), K, length(Tf)))
    cat(sprintf("   %d windows tied with the best; %d within 1e-4; %d distinct scores inside the nominal top-20\n",
                sum(s >= max(s) - EPS), sum(s >= max(s) - 1e-4),
                length(unique(round(top[1:K], 12)))))

    s_b <- t(apply(mf_b, 1, window_scores, w = w))
    taus <- apply(s_b, 1, function(v) kendall_b(s, v))
    jacs <- apply(s_b, 1, function(v) jaccard(Tf, tier(v, K)))
    cat(sprintf("   bootstrap Kendall tau-b  %.4f  95%% CI [%.4f, %.4f]\n",
                mean(taus), quantile(taus, .025), quantile(taus, .975)))
    cat(sprintf("   bootstrap tier Jaccard   %.4f  95%% CI [%.4f, %.4f]\n",
                mean(jacs), quantile(jacs, .025), quantile(jacs, .975)))
    retention <- sapply(Tf, function(i) mean(apply(s_b, 1, function(v) i %in% tier(v, K))))
    cat(sprintf("   per-window tier retention: min %.3f, median %.3f, max %.3f\n",
                min(retention), median(retention), max(retention)))

    curve <- data.frame()
    for (ss in SUBSIZES[SUBSIZES <= n]) {
      tt <- numeric(NSUB); jj <- numeric(NSUB)
      for (k in seq_len(NSUB)) {
        sel <- sample.int(n, ss)
        s2 <- window_scores(modal_freq(pos_counts(X, sel), ss), w)
        tt[k] <- kendall_b(s, s2); jj[k] <- jaccard(Tf, tier(s2, K))
      }
      curve <- rbind(curve, data.frame(n = ss,
          kendall_tau_b_mean = round(mean(tt), 4),
          tier_jaccard_mean = round(mean(jj), 4),
          tier_jaccard_sd = round(sd(jj), 4)))
    }
    print(curve, row.names = FALSE)
    write.csv(curve, file.path(OUT, sprintf("samplesize_%s_w%d.csv", prot, w)), row.names = FALSE)

    gs <- data.frame()
    for (g in GENOS) {
      sel <- which(gt == g); if (length(sel) < 30) next
      s2 <- window_scores(modal_freq(pos_counts(X, sel), length(sel)), w)
      gs <- rbind(gs, data.frame(genotype = g, n = length(sel),
            kendall_tau_b_vs_pooled = round(kendall_b(s, s2), 4),
            tier_jaccard_vs_pooled = round(jaccard(Tf, tier(s2, K)), 4)))
    }
    print(gs, row.names = FALSE)
    write.csv(gs, file.path(OUT, sprintf("genotype_shift_%s_w%d.csv", prot, w)), row.names = FALSE)

    Xu <- unique(X)
    s_u <- window_scores(modal_freq(pos_counts(Xu), nrow(Xu)), w)
    cat(sprintf("   unique-vs-all: Kendall tau-b %.4f, tier Jaccard %.4f\n",
                kendall_b(s, s_u), jaccard(Tf, tier(s_u, K))))

    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      protein = prot, window = w, n = n, n_windows = nW,
      distinct_scores = length(unique(round(s, 12))),
      tier_size = length(Tf),
      boot_tau_b = round(mean(taus), 4),
      boot_tier_jaccard = round(mean(jacs), 4))
  }
}
cat("\n================= SUMMARY =================\n")
print(do.call(rbind, summary_rows), row.names = FALSE)
cat("\nR result files written to:", OUT, "\n")
cat("\nPlease paste the following into the deposit as R/sessionInfo.txt\n")
print(sessionInfo())
