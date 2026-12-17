#' Ribosome density per region (5' UTR, CDS, 3' UTR), pooled over transcripts
#'
#' For every sample, the counts of all transcripts are added up per region and divided by the
#' length of the region (density per kb). Only transcripts with at least 'min_cds_counts'
#' counts in the CDS of that sample are used. If 'rc_rna' is given, the same is done for the
#' RNA-seq samples, which gives the baseline: RNA-seq reads also fall in UTRs, so the UTR/CDS
#' ratio of the Ribo-seq data only means something next to the ratio of the RNA-seq data.
#'
#' @param rc Table from region_counts() (Ribo-seq)
#' @param rc_rna Optional table from region_counts(psite = FALSE) (RNA-seq). Needs 'samples'.
#' @param samples Optional sample table with the columns "sample_name" and pair_col. The
#'   experiment columns (tissue, months, ...) are added to the result; the RNA-seq samples get
#'   the columns of their Ribo-seq pair.
#' @param pair_col Column of samples with the RNA-seq sample name (default "rna_sample")
#' @param min_cds_counts Minimum number of CDS counts of a transcript in a sample (default 10)
#' @param verbose Print a summary (default TRUE)
#' @return A data.frame with one row per sample and region: sample_name, assay, region, n
#'   (counts), region_length, n_transcripts, density_per_kb, relative_to_cds (density divided
#'   by the CDS density of the same sample), plus the experiment columns
#' @export
ribosome_density <- function(rc, rc_rna = NULL, samples = NULL, pair_col = "rna_sample",
                             min_cds_counts = 10, verbose = TRUE) {

  if (!is.null(rc_rna) && is.null(samples)) {
    stop("'rc_rna' needs 'samples' (with the column '", pair_col,
         "') to know which RNA-seq sample belongs to which Ribo-seq sample.", call. = FALSE)
  }

  out <- density_one(rc, min_cds_counts, "Ribo", verbose)
  if (is.null(samples)) return(out)           # experiment columns of rc are kept as they are

  # Ribo-seq and RNA-seq below each other, experiment columns from the sample table
  core <- c("sample_name", "assay", "region", "n", "region_length", "n_transcripts",
            "density_per_kb", "relative_to_cds")
  out <- out[, core]
  if (!is.null(rc_rna)) {
    rna <- density_one(rc_rna, min_cds_counts, "RNA", verbose)
    out <- rbind(out, rna[, core])
  }
  lib <- library_table(samples, pair_col, rna = !is.null(rc_rna))
  idx <- match(paste(out$assay, out$sample_name), paste(lib$assay, lib$library))
  if (anyNA(idx)) {
    stop("Not in 'samples': ", paste(unique(out$sample_name[is.na(idx)]), collapse = ", "),
         call. = FALSE)
  }
  ex  <- setdiff(colnames(lib), c("library", "assay"))
  out <- cbind(out, lib[idx, ex, drop = FALSE])
  rownames(out) <- NULL
  out
}

# Density of one region_counts() table (one assay)
density_one <- function(rc, min_cds_counts, assay, verbose) {
  core <- c("sample_name", "transcript_id", "region", "region_length", "n")
  miss <- setdiff(core, colnames(rc))
  if (length(miss) > 0) {
    stop("The table has to come from region_counts(). Missing column(s): ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
  extra <- setdiff(colnames(rc), core)

  parts  <- list()
  n_used <- c()
  for (s in unique(rc$sample_name)) {
    d  <- rc[rc$sample_name == s, ]
    ok <- d$transcript_id[d$region == "CDS" & d$n >= min_cds_counts]    # transcripts to use
    d  <- d[d$transcript_id %in% ok, ]
    if (nrow(d) == 0) {
      warning("Sample ", s, ": no transcript has at least ", min_cds_counts,
              " CDS counts, skipped.", call. = FALSE)
      next
    }
    regions <- intersect(c("5UTR", "CDS", "3UTR"), unique(d$region))
    n   <- as.numeric(tapply(d$n, d$region, sum)[regions])
    len <- as.numeric(tapply(d$region_length, d$region, sum)[regions])
    ntx <- as.numeric(tapply(d$transcript_id, d$region, length)[regions])
    dens <- n / len * 1000                                              # counts per kb

    part <- data.frame(sample_name = s, assay = assay, region = regions, n = n,
                       region_length = len, n_transcripts = ntx, density_per_kb = dens,
                       relative_to_cds = dens / dens[regions == "CDS"],
                       stringsAsFactors = FALSE)
    if (length(extra) > 0) part <- cbind(part, d[rep(1, length(regions)), extra, drop = FALSE])
    rownames(part) <- NULL
    parts[[s]]  <- part
    n_used[s]   <- ntx[regions == "CDS"]
  }
  if (length(parts) == 0) stop("No sample has transcripts with enough CDS counts.", call. = FALSE)

  if (verbose) {
    message(assay, ": density from ", stats::median(n_used), " transcripts per sample (median; range ",
            min(n_used), " to ", max(n_used), "), CDS counts >= ", min_cds_counts, ".")
  }
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}
