#' Frame of every P-site in the CDS
#'
#' Shifts every mapped 5' end to its P-site (5' end - offset) and counts, per sample and
#' read length, in which frame of the CDS the P-sites fall. Frame 0 = first nucleotide of a codon.
#' With correct offsets most P-sites fall in frame 0.
#'
#' @param mapped Named list of tables from map_to_transcripts()
#' @param annot The list from prepare_annotation() (uses its element tx_info)
#' @param offsets Data frame from find_psite_offsets() (readlength, peak_position).
#'   Read lengths without an offset are left out.
#' @param skip_codons Codons to leave out at the start of the CDS, and before the stop codon (default 5)
#' @param samples Optional data frame with sample_name plus experiment columns to add
#' @param verbose Show a progress bar over the samples. Default TRUE
#' @return A data.frame: sample_name, readlength, frame, n (P-sites), fraction (within the read length)
#' @export
psite_frames <- function(mapped, annot, offsets, skip_codons = 5, samples = NULL, verbose = TRUE) {

  if (is.data.frame(mapped)) stop("'mapped' has to be a named list with one table per sample")
  check_samples(samples, names(mapped))
  check_annot(annot, "tx_info")
  tx_info <- annot$tx_info

  all_rows  <- list()
  n_samples <- length(mapped)
  pb <- if (verbose) utils::txtProgressBar(min = 0, max = n_samples, style = 3) else NULL
  for (i in seq_len(n_samples)) {
    name <- names(mapped)[i]
    if (!is.null(pb)) utils::setTxtProgressBar(pb, i)    # move the bar to sample i
    tab <- mapped[[i]]

    # P-site of every 5' end; keep those in the CDS, without the first and last codons
    v    <- psite_positions(tab, tx_info, offsets, name, samples)
    keep <- in_counted_cds(v, tx_info, skip_codons)
    if (!any(keep)) { say("\n", name, ": no P-sites left, skipping\n", sep = ""); next }

    # frame of every P-site: 0 = first nucleotide of a codon
    frame <- factor((v$cds_pos[keep] - 1) %% 3, levels = 0:2)

    # count the P-sites per read length (rows) and frame (columns)
    n <- tapply(v$count[keep], list(v$readlength[keep], frame), sum)
    n[is.na(n)] <- 0

    res <- data.frame(
      sample_name = name,
      readlength  = rep(as.integer(rownames(n)), times = 3),
      frame       = rep(0:2, each = nrow(n)),
      n           = as.numeric(n),
      stringsAsFactors = FALSE
    )
    res$fraction <- res$n / stats::ave(res$n, res$readlength, FUN = sum)
    all_rows[[name]] <- res
  }

  if (!is.null(pb)) close(pb)
  df <- do.call(rbind, all_rows)
  rownames(df) <- NULL

  # add the experiment columns (tissue, timepoint, ...) if given
  add_sample_columns(df, samples)
}
