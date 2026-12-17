#' Plot the density of the UTRs relative to the CDS (Ribo-seq and RNA-seq)
#'
#' One point per sample. A value of 1 (dashed line) means that the region has the same
#' density as the CDS of the same sample. The y axis is logarithmic. If the table contains
#' RNA-seq samples, they are shown next to the Ribo-seq samples; the RNA-seq value is the
#' baseline for the Ribo-seq value.
#'
#' @param dens Table from ribosome_density()
#' @param group_by Column(s) of dens that define one position on the x axis, e.g. "label"
#'   (one position per sample, a Ribo-seq sample and its RNA partner share the label),
#'   "tissue" or c("tissue", "months")
#' @param regions Regions to show (default the 5' and the 3' UTR)
#' @return A ggplot object, which can be extended with + ggplot2::...
#' @export
plot_density <- function(dens, group_by = "sample_name", regions = c("5UTR", "3UTR")) {

  need <- c("region", "relative_to_cds", "assay", group_by)
  miss <- setdiff(need, colnames(dens))
  if (length(miss) > 0) {
    stop("'dens' has to be the table from ribosome_density(). Missing column(s): ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
  d <- dens[dens$region %in% regions, ]
  if (nrow(d) == 0) stop("No rows for the regions: ", paste(regions, collapse = ", "), call. = FALSE)
  d$group  <- group_factor(d, group_by)
  d$region <- factor(d$region, levels = regions)

  ggplot2::ggplot(d, ggplot2::aes(x = .data$group, y = .data$relative_to_cds, colour = .data$assay)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_point(size = 2, position = ggplot2::position_jitterdodge(
      jitter.width = 0.15, jitter.height = 0, dodge.width = 0.6)) +
    ggplot2::facet_wrap(~ region, ncol = 1, scales = "free_y") +
    ggplot2::scale_y_log10() +
    ggplot2::scale_colour_manual(values = c("Ribo" = "#0072B2", "RNA" = "#D55E00")) +
    ggplot2::labs(x = NULL, y = "Density relative to the CDS (log scale)", colour = "Assay") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}
