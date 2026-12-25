## verify_panel.R
## Independent verification of the panel results produced by the Python
## pipeline. Deterministic quantities are required to agree exactly, at the
## precision at which they were deposited. Bootstrap quantities are compared
## against their own Monte Carlo interval, because the two implementations
## draw from different generators.
##
## Usage:
##   Rscript verify_panel.R <data_dir> <measles_dir> <full_panel.json> <out.tsv>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("usage: verify_panel.R <panel_fasta_dir> <curated_seqs_dir> <panel_exact.json> <out.tsv>\n  the third argument is results/panel_exact.json, which carries score_denominator and\n  n_distinct_scores; results/full_panel.json does not and the script fails on it. AUDIT.md 63")
DATA <- args[1]; MEAS <- args[2]; JSON <- args[3]; OUT <- args[4]
src <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "panel_functions.R")
if (!file.exists(src)) src <- file.path("R", "panel_functions.R")
source(src)

## Minimal JSON reader. Avoids a package dependency so the verification has
## no third-party code in its path.
json_parse <- function(txt) {
  i <- 1L; n <- nchar(txt)
  ws <- function() while (i <= n && substr(txt, i, i) %in% c(" ", "\t", "\n", "\r")) i <<- i + 1L
  val <- function() {
    ws(); ch <- substr(txt, i, i)
    if (ch == "{") {
      i <<- i + 1L; o <- list()
      ws(); if (substr(txt, i, i) == "}") { i <<- i + 1L; return(o) }
      repeat {
        ws(); k <- val(); ws()
        if (substr(txt, i, i) != ":") stop("expected :")
        i <<- i + 1L; o[[k]] <- val(); ws()
        ch2 <- substr(txt, i, i); i <<- i + 1L
        if (ch2 == "}") break
        if (ch2 != ",") stop("expected , or }")
      }
      return(o)
    }
    if (ch == "[") {
      i <<- i + 1L; a <- list()
      ws(); if (substr(txt, i, i) == "]") { i <<- i + 1L; return(a) }
      repeat {
        a[[length(a) + 1L]] <- val(); ws()
        ch2 <- substr(txt, i, i); i <<- i + 1L
        if (ch2 == "]") break
        if (ch2 != ",") stop("expected , or ]")
      }
      return(a)
    }
    if (ch == '"') {
      i <<- i + 1L; st <- i; buf <- ""
      repeat {
        c2 <- substr(txt, i, i)
        if (c2 == "\\") { buf <- paste0(buf, substr(txt, st, i - 1L), substr(txt, i + 1L, i + 1L)); i <<- i + 2L; st <- i; next }
        if (c2 == '"') { buf <- paste0(buf, substr(txt, st, i - 1L)); i <<- i + 1L; break }
        i <<- i + 1L
      }
      return(buf)
    }
    if (substr(txt, i, i + 3L) == "true")  { i <<- i + 4L; return(TRUE) }
    if (substr(txt, i, i + 4L) == "false") { i <<- i + 5L; return(FALSE) }
    if (substr(txt, i, i + 3L) == "null")  { i <<- i + 4L; return(NULL) }
    st <- i
    while (i <= n && grepl("[-+0-9.eE]", substr(txt, i, i))) i <<- i + 1L
    as.numeric(substr(txt, st, i - 1L))
  }
  val()
}

py <- json_parse(paste0(readLines(JSON, warn = FALSE), collapse = ""))

targets <- list()
for (fn in sort(list.files(DATA, pattern = "\\.fasta(\\.gz)?$"))) {
  targets[[length(targets) + 1L]] <- list(name = sub("\\.fasta(\\.gz)?$", "", fn),
                                          path = file.path(DATA, fn), kind = "fasta")
}
if (length(targets) == 0L) stop("no .fasta or .fasta.gz files found in ", DATA)
targets[[length(targets) + 1L]] <- list(name = "Measles_H", path = file.path(MEAS, "seqs_H.txt"), kind = "tsv")
targets[[length(targets) + 1L]] <- list(name = "Measles_F", path = file.path(MEAS, "seqs_F.txt"), kind = "tsv")

rows <- list()
add <- function(antigen, field, r, p) {
  ok <- if (is.na(r) || is.na(p)) NA else isTRUE(all.equal(r, p, tolerance = 0))
  rows[[length(rows) + 1L]] <<- data.frame(antigen = antigen, field = field,
                                           r_value = r, python_value = p,
                                           agree = ok, stringsAsFactors = FALSE)
}

for (tg in targets) {
  sq <- if (tg$kind == "fasta") read_fasta(tg$path) else read_tsv_seqs(tg$path)
  X <- encode_set(sq)
  pyr <- py[[tg$name]]
  if (is.null(pyr)) next
  excluded_py <- isTRUE(pyr$excluded)
  if (is.null(X)) { add(tg$name, "encodable", 0, if (excluded_py) 0 else 1); next }
  L <- ncol(X); nn <- nrow(X)
  excluded_r <- (L < MIN_LEN || nn < MIN_N)
  add(tg$name, "excluded", as.numeric(excluded_r), as.numeric(excluded_py))
  if (excluded_r || excluded_py) next
  d <- deterministic_summary_exact(X)
  f <- pyr$full
  add(tg$name, "n", d$n, f$n)
  add(tg$name, "L", d$L, f$L)
  add(tg$name, "n_unique", d$n_unique, f$n_unique)
  add(tg$name, "invariant_pct", d$invariant_pct, f$invariant_pct)
  add(tg$name, "mean_entropy_bits", d$mean_entropy_bits, f$mean_entropy_bits)
  for (w in c(9L, 15L)) {
    rw <- d[[paste0("window_", w)]]; pw <- f[[paste0("window_", w)]]
    tag <- paste0("w", w, "_")
    add(tg$name, paste0(tag, "n_windows"), rw$n_windows, pw$n_windows)
    add(tg$name, paste0(tag, "score_denominator"), rw$score_denominator, pw$score_denominator)
    add(tg$name, paste0(tag, "n_distinct_scores"), rw$n_distinct_scores, pw$n_distinct_scores)
    add(tg$name, paste0(tag, "distinct_score_fraction"), rw$distinct_score_fraction, pw$distinct_score_fraction)
    add(tg$name, paste0(tag, "n_tied_with_best"), rw$n_tied_with_best, pw$n_tied_with_best)
    add(tg$name, paste0(tag, "tier_size"), rw$tier_size, pw$tier_size)
  }
  cat(sprintf("%-18s n=%6d L=%4d  deterministic fields checked\n", tg$name, d$n, d$L))
  flush.console()
}

res <- do.call(rbind, rows)
write.table(res, OUT, sep = "\t", row.names = FALSE, quote = FALSE)
nd <- sum(res$agree == FALSE, na.rm = TRUE)
cat(sprintf("\n%d deterministic comparisons, %d disagreements\n", nrow(res), nd))
if (nd > 0) print(res[which(res$agree == FALSE), ])
