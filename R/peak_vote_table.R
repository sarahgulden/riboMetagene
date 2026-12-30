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

  absent <- setdiff(offset_by, names(signal_df))
  if (length(absent) > 0) {
    stop("offset_by column(s) not found in signal_df: ", paste(absent, collapse = ", "))
  }
  if (!is.null(readlengths)) {
    signal_df <- signal_df[signal_df$readlength %in% readlengths, ]
  }

  # one vote per sample and read length
  top1 <- top_upstream_peaks(signal_df, n = 1, value = value, from = from,
                             offset_by = offset_by)

  # which group does each vote belong to? (one label per vote)
  grp <- if (is.null(offset_by)) {
    rep("all samples", nrow(top1))
  } else {
    do.call(paste, c(top1[offset_by], sep = " | "))
  }

  # count the votes per read length, group and position
  votes <- as.data.frame(table(readlength = top1$readlength, grp = grp,
                               position = top1$position),
                         stringsAsFactors = FALSE)
  votes <- votes[votes$Freq > 0, ]
  votes$readlength <- as.numeric(votes$readlength)
  votes$position   <- as.numeric(votes$position)
  names(votes)[names(votes) == "Freq"] <- "n_samples"

  # share of the samples in the same read length and group
  total <- stats::ave(votes$n_samples, votes$readlength, votes$grp, FUN = sum)
  votes$share <- round(100 * votes$n_samples / total, 1)

  # most votes first; equal votes -> more negative position first
  votes <- votes[order(votes$readlength, votes$grp, -votes$n_samples, votes$position), ]
  votes$winner <- !duplicated(paste(votes$readlength, votes$grp))

  # bring the group columns back (match() keeps the row order, merge() would not)
  if (!is.null(offset_by)) {
    lookup <- unique(data.frame(grp = grp, top1[, offset_by, drop = FALSE],
                                stringsAsFactors = FALSE))
    votes[offset_by] <- lookup[match(votes$grp, lookup$grp), offset_by, drop = FALSE]
  }
  votes$grp <- NULL

  rownames(votes) <- NULL
  votes[, c("readlength", offset_by, "position", "n_samples", "share", "winner")]
}
