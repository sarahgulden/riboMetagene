#' Counts per transcript and region (5' UTR, CDS, 3' UTR)
#'
#' Ribo-seq (psite = TRUE): shifts every mapped 5' end to its P-site (5' end - offset), like
#' psite_frames(), and counts the P-sites in the 5' UTR, the CDS and the 3' UTR of every
#' transcript. Pass only the offsets of the read lengths you want to use: read lengths
#' without an offset are left out.
#' RNA-seq (psite = FALSE): counts the 5' ends as they are, without a shift and without
#' offsets, for all read lengths.
#' These raw counts are the basis for ribosome density and translation efficiency.
#'
#' @param mapped Named list of tables from map_to_transcripts()
#' @param annot The list from prepare_annotation() (uses its element tx_info)
#' @param offsets Data frame from find_psite_offsets() (readlength, peak_position).
#'   Needed if psite = TRUE, ignored (with a warning) if psite = FALSE
#' @param psite TRUE (default): shift the 5' ends to the P-site with the offsets.
#'   FALSE: count the 5' ends without a shift, for example for RNA-seq
#' @param skip_codons Codons left out at the start and the end of the CDS, and the stop
#'   codon (default 5, as in psite_frames()). The counted CDS length is
#'   cds_len - 3 - 6 * skip_codons
#' @param samples Optional data frame with sample_name plus experiment columns to add
#' @param verbose Show a progress bar over the samples and the share of the counts per region. Default TRUE
#' @return A data.frame with one row per sample, transcript and region: sample_name,
#'   transcript_id, region ("5UTR", "CDS", "3UTR"), region_length (nucleotides counted),
#'   n (P-sites, or 5' ends if psite = FALSE). Transcripts without counts in a region have n = 0.
#' @export
region_counts <- function(mapped, annot, offsets = NULL, psite = TRUE, skip_codons = 5,
                          samples = NULL, verbose = TRUE) {

  if (is.data.frame(mapped)) stop("'mapped' has to be a named list with one table per sample")
  check_annot(annot, "tx_info")
  tx_info <- annot$tx_info

  if (psite && is.null(offsets)) {
    stop("'offsets' is missing: pass the offsets from find_psite_offsets(), ",
         "or set psite = FALSE to count the 5' ends without a shift (for example RNA-seq).")
  }
  if (!psite && !is.null(offsets)) {
    warning("'offsets' is ignored because psite = FALSE.", call. = FALSE)
  }

  # ---- template: one row per transcript and region, with the nucleotides that are counted ----
  # (the CDS is shortened by the skipped codons and the stop codon)
  cds_counted <- tx_info$cds_len - 3 - 6 * skip_codons
  template <- data.frame(
    transcript_id = rep(tx_info$transcript_id, times = 3),
    region        = rep(c("5UTR", "CDS", "3UTR"), each = nrow(tx_info)),
    region_length = c(tx_info$utr5_len, cds_counted, tx_info$utr3_len),
    stringsAsFactors = FALSE
  )
  template     <- template[template$region_length > 0, ]   # a region with no length cannot have a density
  template_key <- paste(template$transcript_id, template$region, sep = "|")

  all_rows  <- list()
  n_samples <- length(mapped)
  pb <- if (verbose) utils::txtProgressBar(min = 0, max = n_samples, style = 3) else NULL
  for (i in seq_len(n_samples)) {
    name <- names(mapped)[i]
    if (!is.null(pb)) utils::setTxtProgressBar(pb, i)
    tab <- mapped[[i]]

    # 1. offset of every row (0 without P-site shift) and transcript info; drop rows without them
    if (psite) {
      off_s <- offsets_for_sample(offsets, name, samples)
      off   <- off_s$peak_position[match(tab$readlength, off_s$readlength)]
    } else {
      off <- rep(0, nrow(tab))
    }
    r   <- match(tab$transcript_id, tx_info$transcript_id)
    ok  <- !is.na(off) & !is.na(r)
    tab <- tab[ok, ]
    off <- off[ok]
    r   <- r[ok]

    # 2. P-site on the transcript, and its position in the CDS (1 = first nucleotide of the start codon)
    psite_pos <- tab$tx_pos - off
    cds_pos   <- psite_pos - tx_info$utr5_len[r]
    cds_len   <- tx_info$cds_len[r]

    # 3. region of every position
    region <- ifelse(cds_pos <= 0, "5UTR", ifelse(cds_pos > cds_len, "3UTR", "CDS"))

    # 4. keep positions that lie on the transcript; in the CDS also leave out the
    #    first and last codons and the stop codon (same rule as psite_frames())
    on_tx   <- psite_pos >= 1 & psite_pos <= tx_info$tx_length[r]
    cds_ok  <- region != "CDS" |
      (cds_pos > 3 * skip_codons & cds_pos <= cds_len - 3 - 3 * skip_codons)
    keep    <- on_tx & cds_ok

    # 5. sum the counts per transcript and region, and put them into the template (zeros stay)
    n_vec <- numeric(nrow(template))
    if (any(keep)) {
      sums <- rowsum(tab$count[keep], paste(tab$transcript_id[keep], region[keep], sep = "|"))
      idx  <- match(rownames(sums), template_key)
      good <- !is.na(idx)                       # regions without length are not in the template
      n_vec[idx[good]] <- sums[good, 1]
    }
    all_rows[[name]] <- data.frame(sample_name = name, template, n = n_vec,
                                   stringsAsFactors = FALSE)
  }
  if (!is.null(pb)) close(pb)

  df <- do.call(rbind, all_rows)
  rownames(df) <- NULL

  # share of the counts per region over all samples (a quick sanity check)
  if (verbose) {
    tot  <- tapply(df$n, df$region, sum)
    pct  <- 100 * tot / sum(tot)
    what <- if (psite) "P-sites" else "5' ends"
    message(what, " per region (all samples): CDS ", sprintf("%.1f", pct[["CDS"]]),
            " %, 5' UTR ", sprintf("%.1f", pct[["5UTR"]]),
            " %, 3' UTR ", sprintf("%.1f", pct[["3UTR"]]), " %")
  }

  # add the experiment columns (tissue, timepoint, ...) if given; match() keeps the row order
  if (!is.null(samples)) {
    meta <- samples[, setdiff(colnames(samples), c("filepath", "filename", "sample_name")), drop = FALSE]
    df   <- cbind(df, meta[match(df$sample_name, samples$sample_name), , drop = FALSE])
    rownames(df) <- NULL
  }
  df
}
