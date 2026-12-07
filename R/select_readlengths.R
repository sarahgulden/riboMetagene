#' Suggest read lengths with consistent offsets and clear periodicity
#'
#' A read length is suggested if (1) at least `min_agree` of the samples have their start-codon
#' peak at the offset that is applied to them, and (2) in at least `min_frame0` of the samples
#' frame 0 is the dominant frame of the P-sites in the CDS. Both are shares over all samples.
#' With offsets per sample, (1) is always 1 and only (2) decides.
#'
#' This is only a suggestion. Nothing is applied: you choose the read lengths yourself.
#'
#' @param offsets Data frame from find_psite_offsets()
#' @param score Data frame from periodicity_score()
#' @param min_agree Minimum share of samples at their offset (default 0.9)
#' @param min_frame0 Minimum share of samples with frame 0 dominant (default 0.8)
#' @return The suggested read lengths (the table of both criteria is printed)
#' @export
select_readlengths <- function(offsets, score, min_agree = 0.9, min_frame0 = 0.8) {

  peaks <- attr(offsets, "peaks")
  if (is.null(peaks)) stop("'offsets' has to come from find_psite_offsets()", call. = FALSE)

  group_cols <- setdiff(colnames(offsets), c("readlength", "peak_position"))
  by_cols    <- c("readlength", group_cols)

  # the offset that applies to every sample's own peak: the shared one, its group's, or its own
  p <- merge(peaks[, unique(c("sample_name", by_cols, "position")), drop = FALSE],
             offsets[, c(by_cols, "peak_position")], by = by_cols, all.x = TRUE)
  p$agrees <- p$position == p$peak_position

  res <- data.frame(readlength = sort(unique(offsets$readlength)))
  res$offset <- vapply(res$readlength, function(rl) {
    o <- unique(offsets$peak_position[offsets$readlength == rl])
    if (length(o) == 1) as.character(o) else paste(range(o), collapse = " to ")
  }, character(1))
  res$agree  <- as.numeric(tapply(p$agrees, p$readlength, mean, na.rm = TRUE)[as.character(res$readlength)])
  res$frame0 <- as.numeric(tapply(score$dominant_frame == 0, score$readlength, mean,
                                  na.rm = TRUE)[as.character(res$readlength)])
  res$keep   <- !is.na(res$agree) & !is.na(res$frame0) &
    res$agree >= min_agree & res$frame0 >= min_frame0

  print(data.frame(readlength = res$readlength, offset = res$offset,
                   agree = round(res$agree, 2), frame0_dominant = round(res$frame0, 2), keep = res$keep))
  if ("sample_name" %in% group_cols) {
    cat("Offsets are per sample, so `agree` is always 1: read lengths are judged by frame 0 only.\n")
  }
  cat("Suggested read lengths:", paste(res$readlength[res$keep], collapse = ", "), "\n")
  res$readlength[res$keep]
}
