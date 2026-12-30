#' Translation efficiency (TE) per transcript
#'
#' TE = ribosome footprints in the CDS / RNA-seq reads in the CDS. Both libraries are scaled
#' by their total CDS counts (counts per million), so TE = ribo_cpm / rna_cpm. Every Ribo-seq
#' sample is compared with its partner RNA-seq sample (a column of the sample table).
#' A transcript gets a TE only if it has at least min_counts in both samples.
#'
#' @param rc_ribo The table from region_counts() of the Ribo-seq data (psite = TRUE)
#' @param rc_rna The table from region_counts() of the RNA-seq data (psite = FALSE)
#' @param samples Sample table of the Ribo-seq samples: sample_name, the column with the
#'   name of the partner RNA-seq sample (pair_col), and your experiment columns
#' @param pair_col Column of samples with the RNA-seq sample name of every Ribo-seq sample
#'   (default "rna_sample")
#' @param min_counts Minimum counts in the CDS in the Ribo-seq and in the RNA-seq sample
#'   for a transcript to get a TE (default 10)
#' @param verbose Print a summary. Default TRUE
#' @return A data.frame with one row per Ribo-seq sample and transcript: sample_name,
#'   rna_sample, transcript_id, ribo_n, rna_n (counts in the CDS), ribo_cpm, rna_cpm, te,
#'   log2_te (NA if a count is below min_counts) and the experiment columns of samples.
#' @export
translation_efficiency <- function(rc_ribo, rc_rna, samples, pair_col = "rna_sample",
                                   min_counts = 10, verbose = TRUE) {


  need <- c("sample_name", "transcript_id", "region", "n")
  for (nm in c("rc_ribo", "rc_rna")) {
    miss <- setdiff(need, colnames(get(nm)))
    if (length(miss) > 0) {
      stop("'", nm, "' has to be the table from region_counts(). Missing columns: ",
           paste(miss, collapse = ", "), call. = FALSE)
    }
  }
  if (!all(c("sample_name", pair_col) %in% colnames(samples))) {
    stop("'samples' needs the columns sample_name and ", pair_col,
         " (the name of the partner RNA-seq sample of every Ribo-seq sample).", call. = FALSE)
  }

  #CDS counts only
  ribo <- rc_ribo[rc_ribo$region == "CDS", c("sample_name", "transcript_id", "n")]
  rna  <- rc_rna[rc_rna$region == "CDS",  c("sample_name", "transcript_id", "n")]
  colnames(ribo)[3] <- "ribo_n"

  #partner RNA sample of every Ribo sample
  ribo_samples <- unique(ribo$sample_name)
  partner <- samples[[pair_col]][match(ribo_samples, samples$sample_name)]
  if (any(is.na(partner))) {
    stop("These Ribo-seq samples have no partner in samples$", pair_col, ": ",
         paste(utils::head(ribo_samples[is.na(partner)], 3), collapse = ", "), call. = FALSE)
  }
  not_found <- setdiff(partner, rna$sample_name)
  if (length(not_found) > 0) {
    stop("These partner samples are not in rc_rna: ",
         paste(utils::head(not_found, 3), collapse = ", "), call. = FALSE)
  }
  ribo$rna_sample <- partner[match(ribo$sample_name, ribo_samples)]

  #RNA counts of the partner sample for every transcript
  rna_key    <- paste(rna$sample_name, rna$transcript_id, sep = "|")
  ribo$rna_n <- rna$n[match(paste(ribo$rna_sample, ribo$transcript_id, sep = "|"), rna_key)]

  #library sizes = total CDS counts, counts per million
  ribo_size <- tapply(ribo$ribo_n, ribo$sample_name, sum)
  rna_size  <- tapply(rna$n, rna$sample_name, sum)
  ribo$ribo_cpm <- ribo$ribo_n / unname(ribo_size[ribo$sample_name]) * 1e6
  ribo$rna_cpm  <- ribo$rna_n  / unname(rna_size[ribo$rna_sample]) * 1e6

  #TE only where both counts are high enough
  ok <- !is.na(ribo$rna_n) & ribo$ribo_n >= min_counts & ribo$rna_n >= min_counts
  ribo$te      <- ifelse(ok, ribo$ribo_cpm / ribo$rna_cpm, NA_real_)
  ribo$log2_te <- log2(ribo$te)

  out <- ribo[, c("sample_name", "rna_sample", "transcript_id", "ribo_n", "rna_n",
                  "ribo_cpm", "rna_cpm", "te", "log2_te")]
  rownames(out) <- NULL

  #experiment columns of the sample table (same lookup as in ribosome_density())
  lib <- library_table(samples, pair_col, rna = FALSE)          # only the Ribo-seq libraries are needed
  idx <- match(paste("Ribo", out$sample_name), paste(lib$assay, lib$library))
  if (anyNA(idx)) {
    stop("Not in 'samples': ", paste(unique(out$sample_name[is.na(idx)]), collapse = ", "),
         call. = FALSE)
  }
  ex  <- setdiff(colnames(lib), c("library", "assay", "sample_name", "rna_sample", pair_col))
  if (length(ex) > 0) {
    out <- cbind(out, lib[idx, ex, drop = FALSE])
    rownames(out) <- NULL
  }

  if (verbose) {
    n_te   <- tapply(!is.na(out$te), out$sample_name, sum)
    med_te <- tapply(out$log2_te, out$sample_name, stats::median, na.rm = TRUE)
    message("TE for ", length(ribo_samples), " Ribo-seq samples (counts >= ", min_counts,
            " in both libraries). Transcripts with a TE per sample: median ", stats::median(n_te),
            ", range ", min(n_te), " to ", max(n_te), ". Median log2 TE per sample: ",
            sprintf("%.2f", min(med_te)), " to ", sprintf("%.2f", max(med_te)))
  }
  out
}
