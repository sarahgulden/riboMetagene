#' Plot the share of P-sites (or 5' ends) in the 5' UTR, CDS and 3' UTR
#'
#' One stacked bar per group, split into the three regions (adds up to 100 %). If a group
#' contains several samples, their counts are added up first. With 'rc_rna' the Ribo-seq and
#' the RNA-seq samples are shown in two panels.
#'
#' @param rc Table from region_counts() (Ribo-seq)
#' @param rc_rna Optional table from region_counts(psite = FALSE) (RNA-seq). Needs 'samples'.
#' @param samples Optional sample table (columns "sample_name" and pair_col, plus experiment
#'   columns). Needed if rc_rna is given or if group_by is not a column of rc.
#' @param group_by Column(s) that define one bar, e.g. "label" (one bar per sample, Ribo-seq
#'   and RNA-seq of a pair have the same label), "tissue", "months" or c("tissue", "months")
#' @param pair_col Column of samples with the RNA-seq sample name (default "rna_sample")
#' @param regions Regions to show (default all three)
#' @param ncol Number of panel columns (e.g. 2 for wider panels).
#' @return A ggplot object, which can be extended with + ggplot2::...
#' @export
plot_region_share <- function(rc, rc_rna = NULL, samples = NULL, group_by = "sample_name",
                              pair_col = "rna_sample", regions = c("5UTR", "CDS", "3UTR"),
                              ncol = 2) {

  if (!is.null(rc_rna) && is.null(samples)) {
    stop("'rc_rna' needs 'samples' (with the column '", pair_col,
         "') to know which RNA-seq sample belongs to which Ribo-seq sample.", call. = FALSE)
  }
  tag <- function(x, assay) {
    if (!all(c("sample_name", "region", "n") %in% colnames(x))) {
      stop("The tables have to come from region_counts().", call. = FALSE)
    }
    data.frame(sample_name = x$sample_name, assay = assay, region = x$region, n = x$n,
               stringsAsFactors = FALSE)
  }

  # 1) one table with the counts and the experiment columns
  if (is.null(samples)) {
    d <- rc
    d$assay <- "Ribo"
  } else {
    d <- tag(rc, "Ribo")
    if (!is.null(rc_rna)) d <- rbind(d, tag(rc_rna, "RNA"))
    lib <- library_table(samples, pair_col, rna = !is.null(rc_rna))
    idx <- match(paste(d$assay, d$sample_name), paste(lib$assay, lib$library))
    if (anyNA(idx)) {
      stop("Not in 'samples': ", paste(unique(d$sample_name[is.na(idx)]), collapse = ", "),
           call. = FALSE)
    }
    ex <- setdiff(colnames(lib), c("library", "assay"))
    d  <- cbind(d, lib[idx, ex, drop = FALSE])
  }
  miss <- setdiff(c("region", "n", group_by), colnames(d))
  if (length(miss) > 0) {
    stop("Column(s) not found: ", paste(miss, collapse = ", "),
         ". Give 'samples' if the column is in the sample table.", call. = FALSE)
  }
  d <- d[d$region %in% regions, ]
  if (nrow(d) == 0) stop("No rows for the regions: ", paste(regions, collapse = ", "), call. = FALSE)

  # 2) add up the counts per group, assay and region, then the share in %
  d$group <- group_factor(d, group_by)
  agg <- stats::aggregate(n ~ group + assay + region, data = d, FUN = sum)
  agg$share  <- 100 * agg$n / stats::ave(agg$n, agg$group, agg$assay, FUN = sum)
  agg$region <- factor(agg$region, levels = regions)

  colours <- c("5UTR" = "orchid3", "CDS" = "lightblue", "3UTR" = "#009E73")
  p <- ggplot2::ggplot(agg, ggplot2::aes(x = .data$group, y = .data$share, fill = .data$region)) +
    ggplot2::geom_col(width = 0.8) +
    ggplot2::scale_fill_manual(values = colours) +
    ggplot2::labs(x = NULL, y = "Share of reads (%)", fill = "Region") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  if (length(unique(agg$assay)) > 1) {
    p <- p + ggplot2::facet_wrap(~ assay, ncol = ncol, scales = "free_x")
  }
  p
}
