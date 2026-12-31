# internal: checks that a table has the columns that the calling function needs
#   needed: columns that the table always has if it comes from the function 'from'
#   own:    columns that the user chose, e.g. with group_by or color_by (NULL = none)
check_columns <- function(x, needed, arg, from, own = NULL) {
  absent <- setdiff(needed, colnames(x))
  if (!is.data.frame(x) || length(absent) > 0) {
    if (!grepl("(", from, fixed = TRUE)) from <- paste0(from, "()")
    stop("'", arg, "' has to be the table from ", from, ".",
         if (is.data.frame(x)) paste0(" Missing column(s): ", paste(absent, collapse = ", ")),
         call. = FALSE)
  }
  absent <- setdiff(own, colnames(x))
  if (length(absent) > 0) {
    stop("Column(s) not found in '", arg, "': ", paste(absent, collapse = ", "),
         ". Check the spelling. Experiment specific columns are only there if you passed ",
         "`samples` when you made the table.", call. = FALSE)
  }
  invisible(TRUE)
}
