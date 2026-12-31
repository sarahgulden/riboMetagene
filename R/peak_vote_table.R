#' Table of the offset votes
#'
#' For every read length (and every group of \code{offset_by}, if given) it
#' counts how many samples have their highest upstream peak at each position.
#' The row marked \code{winner} is the offset that \code{find_psite_offsets()}
#' chooses (ties go to the more negative position). It uses the same
#' \code{offset_by} as \code{find_psite_offsets()}, so it shows exactly the votes
#' behind the offsets you would get. With value = "raw_count" the votes are a diagnostic only: find_psite_offsets() always uses
#' the normalized signal, so its offsets can differ from these winners.
#'
#' @inheritParams plot_top_upstream_peaks
#' @return A data frame: readlength, the offset_by columns (if given), position, n_samples,
#'   share (percent of the samples in the group) and winner.
#' @export
peak_vote_table <- function(signal_df, readlengths = NULL, offset_by = NULL,
                            value = c("signal", "raw_count"), from = NULL) {
  value <- match.arg(value)

  check_columns(signal_df, c("sample_name", "feature", "readlength", "position", value),
                "signal_df", "build_signal_df_tx", own = offset_by)
  if (!is.null(readlengths)) {
    signal_df <- signal_df[signal_df$readlength %in% readlengths, ]
  }

  # one vote per sample and read length
  top1 <- top_upstream_peaks(signal_df, n = 1, value = value, from = from,
                             offset_by = offset_by)

  count_votes(top1, offset_by)
}
