## Minimal JSON reader, no package dependency.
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

