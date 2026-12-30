#' Plot the density of the UTRs relative to the CDS (Ribo-seq and RNA-seq)
#'
#' One point per sample. A value of 1 (dashed line) means that the region has the same
#' density as the CDS of the same sample. The y axis is logarithmic. If the table contains
#' RNA-seq samples, they are shown next to the Ribo-seq samples (different colours); the
#' RNA-seq value is the baseline for the Ribo-seq value. The colour legend (Ribo or RNA) is
#' only shown if the table contains both.
#'
#' @param dens Table from ribosome_density()
#' @param group_by Column(s) of dens that define one position on the x axis, e.g. "label"
#'   (one position per sample, a Ribo-seq sample and its RNA partner share the label),
#'   "tissue" or c("tissue", "months")
#' @param regions Regions to show (default the 5' and the 3' UTR)
#' @param shape_by Optional column of dens that sets the shape of the points, e.g. a replicate
#'   number, to tell the samples of one group apart. Its name is the title of the legend. At
#'   most 8 different values. Default NULL: all points are circles
#' @return A ggplot object, which can be extended with + ggplot2::...
#' @export
plot_density <- function(dens, group_by = "sample_name", regions = c("5UTR", "3UTR"),
                         shape_by = NULL) {

  need <- c("region", "relative_to_cds", "assay", group_by, shape_by)
  miss <- setdiff(need, colnames(dens))
  if (length(miss) > 0) {
    stop("Column(s) missing in 'dens': ", paste(miss, collapse = ", "),
         ". 'dens' has to be the table from ribosome_density() (with `samples`, ",
         "if you use group_by or shape_by).", call. = FALSE)
  }
  d <- dens[dens$region %in% regions, ]
  if (nrow(d) == 0) stop("No rows for the regions: ", paste(regions, collapse = ", "), call. = FALSE)
  d$group  <- group_factor(d, group_by)
  d$region <- factor(d$region, levels = regions)

  # Ribo-seq AND RNA-seq in the table? Only then the colour needs a legend
  both <- length(unique(d$assay)) > 1

  # shapes of the points: one per value of shape_by (filled shapes that are easy to tell apart)
  point_aes <- ggplot2::aes()
  if (!is.null(shape_by)) {
    d$shape_var <- factor(d[[shape_by]])
    n_shapes <- nlevels(d$shape_var)
    if (n_shapes > 8) {
      stop("'", shape_by, "' has ", n_shapes, " different values, but a plot can show at most 8 ",
           "shapes. Use a column with fewer values, e.g. a replicate number (1, 2, 3).", call. = FALSE)
    }
    point_aes <- ggplot2::aes(shape = .data$shape_var)
  }

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$group, y = .data$relative_to_cds,
                                       colour = .data$assay)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_point(mapping = point_aes, size = 2,
                        position = ggplot2::position_jitterdodge(
                          jitter.width = 0.15, jitter.height = 0, dodge.width = 0.6)) +
    ggplot2::facet_wrap(~ region, ncol = 1, scales = "free_y") +
    ggplot2::scale_y_log10() +
    ggplot2::scale_colour_manual(values = c("Ribo" = "#0072B2", "RNA" = "#D55E00"),
                                 name = "Assay", guide = if (both) "legend" else "none") +
    ggplot2::labs(x = NULL, y = "Density relative to the CDS (log scale)") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  if (!is.null(shape_by)) {
    p <- p + ggplot2::scale_shape_manual(values = c(16, 17, 15, 18, 3, 4, 8, 7)[seq_len(n_shapes)],
                                         name = shape_by)
  }
  p
}
