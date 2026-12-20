#' Apply the P-site correction to a signal data frame
#'
#' Shifts the positions so that the P-site offset becomes position 0. If the offsets are per
#' group or per sample (offset_by in find_psite_offsets()), every row is matched with the
#' offset of its own group.
#'
#' Every sample and read length is shifted by its own amount, so at the edges of a window
#' some have no data. With trim_edges = TRUE only the corrected positions that all samples
#' and read lengths cover are kept. This is done separately for every feature (start, stop),
#' so the two windows can have different sizes. Rows without a corrected position (read
#' lengths without an offset) are removed then.
#'
#' @param signal_df Data frame from build_signal_df_tx()
#' @param offsets Data frame from find_psite_offsets()
#' @param trim_edges If TRUE (default), keep only positions that every sample and read length
#'   covers
#' @return signal_df with the added columns peak_position and position_corrected
#'   (position - peak_position)
#' @export
apply_psite_correction <- function(signal_df, offsets, trim_edges = TRUE) {

  # match on the read length and on the group columns of `offsets` (if there are any)
  by_cols <- setdiff(colnames(offsets), "peak_position")
  absent  <- setdiff(by_cols, colnames(signal_df))
  if (length(absent) > 0) {
    stop("Column(s) not found in signal_df: ", paste(absent, collapse = ", "), call. = FALSE)
  }

  corrected <- merge(signal_df, offsets[, c(by_cols, "peak_position")], by = by_cols, all.x = TRUE)
  corrected$position_corrected <- corrected$position - corrected$peak_position

  if (trim_edges) {
    corrected <- corrected[!is.na(corrected$position_corrected), ]
    keep <- rep(TRUE, nrow(corrected))

    # range covered by every sample and read length, separately for each feature
    for (feat in unique(corrected$feature)) {
      is_f <- corrected$feature == feat
      pos  <- corrected$position_corrected[is_f]
      key  <- paste(corrected$sample_name[is_f], corrected$readlength[is_f])
      lo   <- max(tapply(pos, key, min))
      hi   <- min(tapply(pos, key, max))
      if (lo > hi) warning("No corrected position of '", feat, "' is covered by all samples ",
                           "and read lengths", call. = FALSE)
      keep[is_f] <- pos >= lo & pos <= hi
      say("Kept corrected positions ", lo, " to ", hi, " for ", feat,
          " (covered by all samples and read lengths)\n", sep = "")
    }
    corrected <- corrected[keep, ]
    rownames(corrected) <- NULL
  }
  corrected
}
