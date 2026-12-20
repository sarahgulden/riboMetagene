#' How much of the counts come from a few transcripts?
#'
#' For every sample, the share of the CDS counts that lies in the most abundant transcript and in
#' the 'n' most abundant transcripts. A few very abundant transcripts can dominate everything that adds up counts over transcripts, such as the
#' library size of the TE, or the pooled ribosome density. The normalized metagene profile is not
#' affected, because every transcript counts equally there. It can be used for Ribo-seq and for
#' RNA-seq counts (call it once for each table).
#'
#' @param rc Table from region_counts()
#' @param n Number of most abundant transcripts for the second share (default 10)
#' @param what "summary" (default): one row per sample. "top": the n most abundant transcripts
#'   of every sample, one row each
#' @param annot Optional: the list from prepare_annotation(), to add the gene ID (uses its
#'   element tx_info)
#' @param samples Optional data frame with sample_name plus experiment columns to add
#' @param verbose Print a short explanation (default TRUE)
#' @return what = "summary": a data.frame with one row per sample: sample_name, n_top, cds_counts,
#'   top1_transcript_id, top1_share (percent of the CDS counts), top_n_share (percent in the n most
#'   abundant transcripts), plus top1_gene_id and the experiment columns if given.
#'   what = "top": sample_name, rank, transcript_id, n (counts), share and cumulative_share
#'   (percent), plus gene_id if annot is given
#' @export
transcript_dominance <- function(rc, n = 10, what = c("summary", "top"),
                                 annot = NULL, samples = NULL, verbose = TRUE) {

  what <- match.arg(what)
  need <- c("sample_name", "transcript_id", "region", "n")
  if (!is.data.frame(rc) || !all(need %in% colnames(rc))) {
    stop("'rc' has to be the table from region_counts().", call. = FALSE)
  }
  if (!is.null(annot)) {
    check_annot(annot, "tx_info")
    tx_info <- annot$tx_info
  }
  d <- rc[rc$region == "CDS", ]
  if (nrow(d) == 0) stop("'rc' has no CDS rows.", call. = FALSE)

  summary_rows <- list()
  top_rows     <- list()
  for (name in unique(d$sample_name)) {
    x <- d[d$sample_name == name, ]
    x <- x[order(x$n, decreasing = TRUE), ]          # most abundant transcript first
    total <- sum(x$n)
    k <- min(n, nrow(x))

    summary_rows[[name]] <- data.frame(
      sample_name     = name,
      n_top           = n,
      cds_counts      = total,
      top1_transcript_id = x$transcript_id[1],
      top1_share      = if (total > 0) round(100 * x$n[1] / total, 1) else NA_real_,
      top_n_share     = if (total > 0) round(100 * sum(x$n[seq_len(k)]) / total, 1) else NA_real_,
      stringsAsFactors = FALSE)

    share <- if (total > 0) 100 * x$n[seq_len(k)] / total else rep(NA_real_, k)
    top_rows[[name]] <- data.frame(
      sample_name   = name,
      rank          = seq_len(k),
      transcript_id = x$transcript_id[seq_len(k)],
      n             = x$n[seq_len(k)],
      share         = round(share, 2),
      cumulative_share = round(cumsum(share), 2),
      stringsAsFactors = FALSE)
  }

  if (what == "summary") {
    res <- do.call(rbind, summary_rows)
    if (!is.null(annot)) res$top1_gene_id <- tx_info$gene_id[match(res$top1_transcript_id, tx_info$transcript_id)]
    if (!is.null(samples)) {
      meta <- samples[, setdiff(colnames(samples), c("filepath", "filename", "sample_name")), drop = FALSE]
      res  <- cbind(res, meta[match(res$sample_name, samples$sample_name), , drop = FALSE])
    }
    if (verbose) {
      message("Share of the CDS counts in the most abundant transcript (top1_share) and in the ",
              n, " most abundant transcripts (top_n_share)")
    }
  } else {
    res <- do.call(rbind, top_rows)
    if (!is.null(annot)) res$gene_id <- tx_info$gene_id[match(res$transcript_id, tx_info$transcript_id)]
  }
  rownames(res) <- NULL
  res
}
