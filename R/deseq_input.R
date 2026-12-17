#' Build the count matrix and sample table for DESeq2
#'
#' Takes the CDS counts of the Ribo-seq libraries (P-site corrected) and of their paired
#' RNA-seq libraries and puts them side by side in one matrix. Only the samples that are in
#' 'samples' are used, so subset 'samples' to choose, for example, one tissue.
#'
#' @param rc_ribo Table from region_counts() for the Ribo-seq samples
#' @param rc_rna Table from region_counts(psite = FALSE) for the RNA-seq samples
#' @param samples Sample table with the columns "sample_name" (Ribo-seq) and pair_col
#'   (name of the paired RNA-seq sample), plus the experiment columns (tissue, age, ...)
#' @param pair_col Column of samples with the RNA-seq sample name (default "rna_sample")
#' @param min_counts Transcripts with fewer counts than this over all libraries together
#'   are removed (default 10)
#' @param verbose Print a summary (default TRUE)
#' @return A list with
#'   \item{counts}{integer matrix, transcripts x libraries}
#'   \item{coldata}{data.frame with one row per library (same order as the columns of counts):
#'   library, assay ("RNA" is the reference level, then "Ribo"), pair (Ribo-seq sample
#'   name of the pair) and all experiment columns of samples}
#' @export
deseq_input <- function(rc_ribo, rc_rna, samples, pair_col = "rna_sample",
                        min_counts = 10, verbose = TRUE) {

  samples <- as.data.frame(samples)
  miss <- setdiff(c("sample_name", pair_col), colnames(samples))
  if (length(miss) > 0) {
    stop("'samples' is missing column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  }
  ribo_names <- as.character(samples$sample_name)
  rna_names  <- as.character(samples[[pair_col]])

  # 1) CDS count matrices (transcripts x samples) of both assays
  m_ribo <- cds_matrix(rc_ribo, ribo_names, "Ribo-seq")
  m_rna  <- cds_matrix(rc_rna,  rna_names,  "RNA-seq")

  # 2) put them side by side (transcripts that are missing in one table get 0)
  tx <- union(rownames(m_ribo), rownames(m_rna))
  counts <- matrix(0, nrow = length(tx), ncol = length(ribo_names) + length(rna_names),
                   dimnames = list(tx, c(ribo_names, rna_names)))
  counts[rownames(m_ribo), ribo_names] <- m_ribo
  counts[rownames(m_rna),  rna_names]  <- m_rna
  storage.mode(counts) <- "integer"

  # 3) sample table: one row per library, the RNA rows get the experiment columns of their pair
  extra <- samples[, setdiff(colnames(samples), c("sample_name", pair_col)), drop = FALSE]
  rownames(extra) <- NULL
  ribo_rows <- cbind(data.frame(library = ribo_names, assay = "Ribo", pair = ribo_names,
                                stringsAsFactors = FALSE), extra)
  rna_rows  <- cbind(data.frame(library = rna_names, assay = "RNA", pair = ribo_names,
                                stringsAsFactors = FALSE), extra)
  coldata <- rbind(ribo_rows, rna_rows)
  if (any(duplicated(coldata$library))) {
    stop("A library name is used twice: ",
         paste(unique(coldata$library[duplicated(coldata$library)]), collapse = ", "),
         ". Each RNA-seq sample may be paired with one Ribo-seq sample only.", call. = FALSE)
  }
  coldata$assay <- factor(coldata$assay, levels = c("RNA", "Ribo"))   # RNA = reference
  rownames(coldata) <- coldata$library

  # 4) remove transcripts without counts
  keep <- rowSums(counts) >= min_counts
  counts <- counts[keep, , drop = FALSE]

  if (verbose) {
    message("DESeq2 input: ", ncol(counts), " libraries (", length(ribo_names), " Ribo-seq, ",
            length(rna_names), " RNA-seq), ", nrow(counts), " transcripts (",
            sum(!keep), " removed with fewer than ", min_counts, " counts in total).")
  }
  list(counts = counts, coldata = coldata)
}

# CDS counts of the given samples as a matrix (transcripts x samples)
cds_matrix <- function(rc, names, what) {
  d <- rc[rc$region == "CDS", ]
  absent <- setdiff(names, d$sample_name)
  if (length(absent) > 0) {
    stop("Not in the ", what, " table: ", paste(absent, collapse = ", "), call. = FALSE)
  }
  d <- d[d$sample_name %in% names, ]
  m <- tapply(d$n, list(d$transcript_id, d$sample_name), sum)
  m[is.na(m)] <- 0
  m[, names, drop = FALSE]
}
