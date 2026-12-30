#' Find the P-site offset of every read length
#'
#' Uses the start-codon profiles only. Every sample finds its own peak (the highest position
#' before the start codon) for every read length; these peaks are the votes. The offset of a
#' read length is the most common peak (the mode) among the samples that share their offsets.
#' If two positions have the same number of votes, the more negative one is taken.
#'
#' @param signal_df Data frame from build_signal_df_tx() (needs feature, readlength, position,
#'   signal, sample_name and the columns named in offset_by)
#' @param offset_by Which samples share their offsets. NULL (default): all samples share one
#'   offset per read length. "sample_name": every sample gets its own offsets. Any other
#'   column of your sample table (for example "library_prep" or "batch"): one set of offsets
#'   per group. Several columns are possible.
#' @return A data.frame with readlength, peak_position and the offset_by columns (if any).
#'   Two attributes are stored with it: attr(, "peaks") holds the vote of every sample and read
#'   length (its highest peak before the start codon), and attr(, "offset_by") holds the
#'   `offset_by` that was used (NULL if all samples share their offsets). The attributes can
#'   get lost if you subset or merge the table.
#' @export
find_psite_offsets <- function(signal_df, offset_by = NULL) {

  # the columns we group by must exist
  absent <- setdiff(c("sample_name", offset_by), colnames(signal_df))
  if (length(absent) > 0) {
    stop("Column(s) not found in signal_df: ", paste(absent, collapse = ", "),
         ". Did you pass `samples` with these columns?", call. = FALSE)
  }

  start_df <- signal_df[signal_df$feature == "start" & signal_df$position < 0, ]

  # 1. every sample finds its highest peak per read length: its vote
  peak_list <- split(start_df, start_df[c("sample_name", "readlength")])
  peaks <- do.call(rbind, lapply(peak_list, function(d) {
    if (nrow(d) == 0) return(NULL)
    d[which.max(d$signal), ]
  }))
  rownames(peaks) <- NULL

  # 2. show how the samples voted: rows = read length, columns = peak position
  say("Votes per read length (columns = peak position, values = number of samples):\n")
  say_table(table(peaks$readlength, peaks$position))

  # 3. which samples share one set of offsets? (all, a group, or each sample alone)
  grp <- if (is.null(offset_by)) {
    rep("all", nrow(peaks))
  } else {
    do.call(paste, c(peaks[offset_by], sep = " | "))
  }

  # 4. offset of each group and read length = the most common peak position among its votes
  votes <- as.data.frame(table(grp = grp, readlength = peaks$readlength,
                               position = peaks$position), stringsAsFactors = FALSE)
  votes <- votes[votes$Freq > 0, ]
  votes <- votes[order(votes$grp, as.numeric(votes$readlength), -votes$Freq,
                       as.numeric(votes$position)), ]
  best  <- votes[!duplicated(paste(votes$grp, votes$readlength)), ]

  out <- data.frame(grp           = best$grp,
                    readlength    = as.numeric(best$readlength),
                    peak_position = as.numeric(best$position),
                    stringsAsFactors = FALSE)

  if (is.null(offset_by)) {
    out$grp <- NULL
    out <- out[order(out$readlength), ]
  } else {
    # bring the group columns back (tissue, library_prep, ...)
    lookup <- unique(data.frame(grp = grp, peaks[, offset_by, drop = FALSE],
                                stringsAsFactors = FALSE))
    out <- merge(out, lookup, by = "grp")
    out$grp <- NULL
    out <- out[do.call(order, c(out[offset_by], list(out$readlength))),
               c("readlength", offset_by, "peak_position")]

    # with one sample per group this table would just repeat the one above
    if (length(unique(grp)) < length(unique(peaks$sample_name))) {
      say("Offsets per read length (columns = offset, values = number of groups with it):\n")
      say_table(table(out$readlength, out$peak_position))
    }
  }
  rownames(out) <- NULL

  attr(out, "peaks")     <- peaks
  attr(out, "offset_by") <- offset_by
  out
}



# internal: the offsets that apply to one sample (columns readlength, peak_position)
offsets_for_sample <- function(offsets, sample_name, samples = NULL) {

  group_cols <- setdiff(colnames(offsets), c("readlength", "peak_position"))
  if (length(group_cols) == 0) return(offsets[, c("readlength", "peak_position")])

  # the group values of this sample
  info <- if (is.null(samples)) {
    data.frame(sample_name = sample_name, stringsAsFactors = FALSE)
  } else {
    samples[samples$sample_name == sample_name, , drop = FALSE]
  }
  if (nrow(info) == 0) stop("Sample not found in `samples`: ", sample_name, call. = FALSE)

  absent <- setdiff(group_cols, colnames(info))
  if (length(absent) > 0) {
    stop("The offsets are per group (", paste(group_cols, collapse = ", "),
         "), so `samples` with these column(s) is needed", call. = FALSE)
  }

  rows <- rep(TRUE, nrow(offsets))
  for (g in group_cols) rows <- rows & as.character(offsets[[g]]) == as.character(info[[g]][1])
  offsets[rows, c("readlength", "peak_position")]
}
