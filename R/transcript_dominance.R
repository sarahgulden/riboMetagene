#' How much of the reads come from a few transcripts?
#'
#' For every sample, the share of the mapped reads that lies in the most abundant
#' transcript and in the `n` most abundant transcripts. A few very abundant transcripts
#' (for example one gene in kidney or liver) can dominate everything that adds up reads over
#' transcripts, such as the frame distribution or the ribosome density. The normalized
#' metagene profile is not affected, because every transcript counts equally there.
#'
#' A read that lies in exons of two selected transcripts (overlapping genes) is counted for
#' both, as in the mapped tables.
#'
#' @param mapped Named list of tables from map_to_transcripts() (names = sample_name)
#' @param n Number of most abundant transcripts for the second share
#' @param readlengths Optional: only use these read lengths, e.g. 27:29
#' @param annot Optional: the list from prepare_annotation(), to add the gene ID of the most
#'   abundant transcript (uses its element tx_info)
#' @param samples Optional data frame with sample_name plus experiment columns to add
#' @return A data.frame with one row per sample: sample_name, mapped_reads, top1_transcript,
#'   top1_share (percent of the mapped reads), top_n_share (percent in the n most abundant
#'   transcripts), plus top1_gene and the experiment columns if given
#' @export
transcript_dominance <- function(mapped, n = 10, readlengths = NULL,
                                 annot = NULL, samples = NULL) {

  if (is.data.frame(mapped)) stop("'mapped' has to be a named list with one table per sample")
  if (!is.null(annot)) {
    check_annot(annot, "tx_info")
    tx_info <- annot$tx_info
  }

  rows <- lapply(names(mapped), function(name) {
    m <- mapped[[name]]
    if (!is.null(readlengths)) m <- m[m$readlength %in% readlengths, ]

    # reads per transcript, most abundant first
    per_tx <- sort(tapply(m$count, m$transcript_id, sum), decreasing = TRUE)
    if (length(per_tx) == 0) {
      return(data.frame(sample_name = name, mapped_reads = 0, top1_transcript = NA_character_,
                        top1_share = NA_real_, top_n_share = NA_real_, stringsAsFactors = FALSE))
    }
    total <- sum(per_tx)

    data.frame(sample_name     = name,
               mapped_reads    = total,
               top1_transcript = names(per_tx)[1],
               top1_share      = round(100 * unname(per_tx[1]) / total, 1),
               top_n_share     = round(100 * sum(utils::head(per_tx, n)) / total, 1),
               stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, rows)

  if (!is.null(annot)) {
    res$top1_gene <- tx_info$gene_id[match(res$top1_transcript, tx_info$transcript_id)]
  }
  if (!is.null(samples)) {
    meta <- samples[, setdiff(colnames(samples), c("filepath", "filename")), drop = FALSE]
    res  <- merge(res, meta, by = "sample_name")
  }

  cat("Share of the mapped reads in the most abundant transcript (top1_share) and in the",
      n, "most abundant transcripts (top_n_share)\n")
  res
}
