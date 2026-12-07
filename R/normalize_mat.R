#' Filter and normalize a signal matrix
#'
#' Removes rows (sites) with too many zero positions, then applies min-max
#' normalization to each remaining row: the lowest value of the site becomes 0,
#' the highest 1. Every site therefore counts equally, whatever its read number.
#'
#' @param mat A signal matrix (rows = sites, columns = positions in the window)
#' @param threshold A site is kept if its share of zero positions is below this value
#' @param label Optional text describing this matrix (e.g. sample | feature | read length),
#'   printed with the filtering summary
#' @param verbose If FALSE, nothing is printed (build_signal_df_tx() prints its own summary)
#' @return A normalized matrix, or NULL if no rows survive filtering
#' @export
normalize_mat <- function(mat, threshold = 0.8, label = NULL, verbose = TRUE) {

  # filter rows with too many zeros
  zero_prop    <- rowSums(mat == 0) / ncol(mat)
  mat_filtered <- mat[zero_prop < threshold, , drop = FALSE]

  prefix <- if (!is.null(label)) paste0("[", label, "] ") else ""
  if (verbose) {
    cat(prefix, "Kept", nrow(mat_filtered), "of", nrow(mat), "rows after filtering\n")
  }

  if (is.null(nrow(mat_filtered)) || nrow(mat_filtered) == 0) {
    if (verbose) cat(prefix, "No rows survived filtering - skipping\n")
    return(NULL)
  }

  # min-max normalization per row
  minmax_norm <- function(x) {
    if (max(x) == min(x)) return(rep(0, length(x)))
    (x - min(x)) / (max(x) - min(x))
  }

  mat_norm <- t(apply(mat_filtered, 1, minmax_norm))

  return(mat_norm)
}
