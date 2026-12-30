#' How much of the counts come from a few transcripts?
#'
#' For every sample, the share of the CDS counts that lies in the most abundant transcript and in
#' the 'n' most abundant transcripts. A few very abundant transcripts can dominate everything that adds up counts over transcripts, such as the
#' library size of the TE, or the pooled ribosome density. The normalized metagene profile is not
#' affected, because every transcript counts equally there. Give the Ribo-seq counts (`rc`), the
#' RNA-seq counts (`rc_rna`) or both; the result has a column `assay` ("Ribo" or "RNA").
#'
#' @param rc Table from region_counts() for the Ribo-seq samples (optional)
#' @param rc_rna Table from region_counts() for the RNA-seq samples (optional). At least one of
#'   rc and rc_rna is needed
#' @param annot Optional: the list from prepare_annotation(), to add the gene ID (uses its
#'   element tx_info). Give it by name: annot = annot
#' @param n Number of most abundant transcripts for the second share (default 10)
#' @param what "summary" (default): one row per sample. "top": the n most abundant transcripts
#'   of every sample, one row each
#' @param samples Optional sample table with the columns "sample_name" and pair_col. The
#'   experiment columns (tissue, months, ...) are added to the result; the RNA-seq samples get
#'   the columns of their Ribo-seq pair.
#' @param pair_col Column of samples with the RNA-seq sample name (default "rna_sample")
#' @param verbose Print a short explanation (default TRUE)
#' @return what = "summary": a data.frame with one row per sample: sample_name, assay, n_top,
#'   cds_counts, top1_transcript_id, top1_share (percent of the CDS counts), top_n_share (percent
#'   in the n most abundant transcripts), plus top1_gene_id and the experiment columns if given.
#'   what = "top": sample_name, assay, rank, transcript_id, n (counts), share (percent) and cumulative_share
#'   (added percentage of the top transcripts), plus gene_id if annot is given
#' @export
transcript_dominance <- function(rc = NULL, rc_rna = NULL, annot = NULL, n = 10,
                                 what = c("summary", "top"), samples = NULL,
                                 pair_col = "rna_sample", verbose = TRUE) {

  what <- match.arg(what)
  if (is.null(rc) && is.null(rc_rna)) {
    stop("Give rc (Ribo-seq), rc_rna (RNA-seq) or both.", call. = FALSE)
  }
  need <- c("sample_name", "transcript_id", "region", "n")
  for (arg in c("rc", "rc_rna")) {
    x <- get(arg)
    if (!is.null(x) && (!is.data.frame(x) || !all(need %in% colnames(x)))) {
      stop("'", arg, "' has to be the table from region_counts()",
           if (arg == "rc_rna") " (if you passed annot as the second argument: use annot = annot)" else "",
           ".", call. = FALSE)
    }
  }
  if (!is.null(annot)) {
    check_annot(annot, "tx_info")
    tx_info <- annot$tx_info
  }

  # one result per table, then stack them (Ribo-seq first)
  tables <- list(Ribo = rc, RNA = rc_rna)
  tables <- tables[!vapply(tables, is.null, logical(1))]
  parts  <- lapply(names(tables), function(a) dominance_one(tables[[a]], n, a))

  if (what == "summary") {
    res <- do.call(rbind, lapply(parts, function(p) p$summary))
    if (!is.null(annot)) res$top1_gene_id <- tx_info$gene_id[match(res$top1_transcript_id, tx_info$transcript_id)]
    if (!is.null(samples)) {
      # same lookup as in ribosome_density(): the RNA-seq samples get the columns of their Ribo-seq pair
      lib <- library_table(samples, pair_col, rna = !is.null(rc_rna))
      idx <- match(paste(res$assay, res$sample_name), paste(lib$assay, lib$library))
      if (anyNA(idx)) {
        stop("Not in 'samples': ", paste(unique(res$sample_name[is.na(idx)]), collapse = ", "),
             call. = FALSE)
      }
      ex  <- setdiff(colnames(lib), c("library", "assay"))
      res <- cbind(res, lib[idx, ex, drop = FALSE])
    }
    if (verbose) {
      message("Share of the CDS counts in the most abundant transcript (top1_share) and in the ",
              n, " most abundant transcripts (top_n_share)")
    }
  } else {
    res <- do.call(rbind, lapply(parts, function(p) p$top))
    if (!is.null(annot)) res$gene_id <- tx_info$gene_id[match(res$transcript_id, tx_info$transcript_id)]
  }
  rownames(res) <- NULL
  res
}

# internal: the summary and the top table of one count table (one assay)
dominance_one <- function(rc, n, assay) {
  d <- rc[rc$region == "CDS", ]
  if (nrow(d) == 0) stop("The ", assay, " table has no CDS rows.", call. = FALSE)

  summary_rows <- list()
  top_rows     <- list()
  for (name in unique(d$sample_name)) {
    x <- d[d$sample_name == name, ]
    x <- x[order(x$n, decreasing = TRUE), ]          # most abundant transcript first
    total <- sum(x$n)
    k <- min(n, nrow(x))

    summary_rows[[name]] <- data.frame(
      sample_name     = name,
      assay           = assay,
      n_top           = n,
      cds_counts      = total,
      top1_transcript_id = x$transcript_id[1],
      top1_share      = if (total > 0) round(100 * x$n[1] / total, 1) else NA_real_,
      top_n_share     = if (total > 0) round(100 * sum(x$n[seq_len(k)]) / total, 1) else NA_real_,
      stringsAsFactors = FALSE)

    share <- if (total > 0) 100 * x$n[seq_len(k)] / total else rep(NA_real_, k)
    top_rows[[name]] <- data.frame(
      sample_name   = name,
      assay         = assay,
      rank          = seq_len(k),
      transcript_id = x$transcript_id[seq_len(k)],
      n             = x$n[seq_len(k)],
      share         = round(share, 2),
      cumulative_share = round(cumsum(share), 2),
      stringsAsFactors = FALSE)
  }
  list(summary = do.call(rbind, summary_rows), top = do.call(rbind, top_rows))
}
