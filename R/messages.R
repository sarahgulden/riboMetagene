# Text for the otput, sent as a message instead of plain output. The arguments are joined
# like in cat(), so say() can replace cat() one to one. Messages look the same everywhere,
# and they can be silenced with suppressMessages() or `message: false` in Quarto.
say <- function(..., sep = " ") {
  txt <- paste(unlist(lapply(list(...), as.character)), collapse = sep)
  message(sub("[ \n]+$", "", txt))        # message() adds the final line break itself
}

# A table (data frame, matrix, table) as a message
say_table <- function(x, ...) {
  message(paste(utils::capture.output(print(x, ...)), collapse = "\n"))
}


# internal: remove the part that all names have in common at the end
# (for example "_trim_v2_no_rrna_Aligned.sortedByCoord.out"), cut at a "_" or "."
shorten_names <- function(x) {
  if (length(x) < 2) return(x)
  rev_chars <- lapply(strsplit(x, ""), rev)
  n_min <- min(lengths(rev_chars))
  k <- 0
  while (k < n_min && length(unique(vapply(rev_chars, function(ch) ch[k + 1], ""))) == 1) k <- k + 1
  if (k == 0) return(x)
  suffix <- substring(x[1], nchar(x[1]) - k + 1)
  p <- regexpr("[_.]", suffix)               # first "_" or "." in the common end
  if (p < 0) return(x)
  short <- substr(x, 1, nchar(x) - (k - p + 1))
  if (any(short == "") || anyDuplicated(short)) return(x)
  short
}
