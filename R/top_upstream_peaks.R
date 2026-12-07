#' The highest peaks before the start codon
#'
#' For every sample (or group) and read length, lists the `n` positions with the most
#' 5' ends upstream of the start codon, and the share of the upstream 5' ends that each
#' peak holds. A clear offset shows as one peak with a large share. Two similar peaks
#' mean that the read length mixes two offsets.
#'
#' @param signal_df Output of build_signal_df_tx() (the `signal` element of the pipeline).
#'   Only the "start" feature is used.
#' @param n Number of peaks per sample and read length
#' @param value "signal" (default): mean of the normalized sites, the same profile that the
#'   offset vote uses, in which every transcript counts equally. "raw_count": sum of the raw
#'   5' end counts of the kept sites. Every read counts equally, so a few very abundant
#'   transcripts can decide the result. Use it as a diagnostic.
#' @param group_cols Columns that define a group, besides `readlength`
#' @param from Optional: first position to include, e.g. -20 (default: the whole window)
#' @return A data.frame with the group columns, `readlength`, `rank`, `position`,
#'   `value` and `fraction` (value divided by the sum over all positions before the
#'   codon). Ties go to the more negative position.
#' @export
top_upstream_peaks <- function(signal_df, n = 3, value = c("signal", "raw_count"),
                               group_cols = "sample_name", from = NULL) {
  value <- match.arg(value)
  needed <- c("feature", "readlength", "position", value, group_cols)
  missing_cols <- setdiff(needed, colnames(signal_df))
  if (length(missing_cols) > 0) {
    stop("Column(s) not found in signal_df: ", paste(missing_cols, collapse = ", "))
  }

  d <- signal_df[signal_df$feature == "start" & signal_df$position < 0, , drop = FALSE]
  if (!is.null(from)) d <- d[d$position >= from, , drop = FALSE]
  if (nrow(d) == 0) stop("No start codon positions before the codon in signal_df")

  keys <- unique(c(group_cols, "readlength"))
  grp  <- interaction(d[keys], drop = TRUE, lex.order = TRUE)

  out <- lapply(split(d, grp), function(g) {
    g   <- g[order(-g[[value]], g$position), , drop = FALSE]   # ties: more negative first
    tot <- sum(g[[value]])
    top <- utils::head(g, n)
    data.frame(top[keys], rank = seq_len(nrow(top)), position = top$position,
               value = top[[value]],
               fraction = if (tot > 0) top[[value]] / tot else NA_real_,
               row.names = NULL, stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}
