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
