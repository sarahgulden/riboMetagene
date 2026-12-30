#' Plot the dominance of the most abundant transcripts per sample
#'
#' One dot per sample: the share of the CDS counts in the most abundant transcript (upper panel)
#' and in the n most abundant transcripts (lower panel). If the table has a column `assay`
#' (from transcript_dominance(assay = ...)), Ribo-seq and RNA-seq samples get different colours;
#' the colour legend is only shown if both are in the table.
#'
#' @param dom Table from transcript_dominance() (what = "summary"). Ribo-seq and
#'   RNA-seq can be shown together (and drawn in different colors) if rc and rc_rna are given.
#' @param group_by Column(s) of dom that define one position on the x axis, e.g. "label"
#'   (a Ribo-seq sample and its RNA partner share the label), "tissue" or c("tissue", "months").
#'   Samples with the same values share a position. Default "sample_name"
#' @param shape_by Optional column of dom for the shape of the points, e.g. a replicate number,
#'   to tell the samples of one group apart. At most 8 different values
#' @return A ggplot object, which can be extended with + ggplot2::...
#' @export
plot_dominance <- function(dom, group_by = "sample_name", shape_by = NULL) {

  need <- c("top1_share", "top_n_share", "n_top", group_by, shape_by)
  miss <- setdiff(need, colnames(dom))
  if (length(miss) > 0) {
    stop("'dom' has to be the table from transcript_dominance() (what = \"summary\"). Missing column(s): ",
         paste(miss, collapse = ", "), call. = FALSE)
  }

  # x position and shape are groups, also if the columns hold numbers (months, replicate)
  dom$group <- group_factor(dom, group_by)
  has_assay <- "assay" %in% colnames(dom)
  both      <- has_assay && length(unique(dom$assay)) > 1
  if (!is.null(shape_by)) {
    dom$shape_var <- factor(dom[[shape_by]])
    n_shapes <- nlevels(dom$shape_var)
    if (n_shapes > 8) {
      stop("'", shape_by, "' has ", n_shapes, " different values, but a plot can show at most 8 ",
           "shapes. Use a column with fewer values, e.g. a replicate number (1, 2, 3).", call. = FALSE)
    }
  }

  # long table: the two shares of every sample, one above the other
  lv   <- c("Most abundant transcript", paste("Top", dom$n_top[1], "transcripts"))
  base <- dom[, intersect(c("group", "assay", "shape_var"), colnames(dom)), drop = FALSE]
  long <- rbind(cbind(base, measure = lv[1], share = dom$top1_share),
                cbind(base, measure = lv[2], share = dom$top_n_share))
  long$measure <- factor(long$measure, levels = lv)

  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$group, y = .data$share))
  if (has_assay) p <- p + ggplot2::aes(colour = .data$assay)
  if (!is.null(shape_by)) p <- p + ggplot2::aes(shape = .data$shape_var)

  # with two assays the points are also moved apart sideways, so that Ribo and RNA do not overlap
  pos <- if (has_assay) {
    ggplot2::position_jitterdodge(jitter.width = 0.15, jitter.height = 0, dodge.width = 0.6, seed = 1)
  } else {
    ggplot2::position_jitter(width = 0.15, height = 0, seed = 1)
  }

  p <- p +
    ggplot2::geom_point(size = 2.5, na.rm = TRUE, position = pos) +
    ggplot2::facet_wrap(~ measure, ncol = 1, scales = "free_y") +
    ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = NULL, y = "Share of the CDS counts (%)") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  if (has_assay) {
    p <- p + ggplot2::scale_colour_manual(values = c("Ribo" = "#0072B2", "RNA" = "#D55E00"),
                                          name = "Assay", guide = if (both) "legend" else "none")
  }
  if (!is.null(shape_by)) {
    p <- p + ggplot2::scale_shape_manual(values = c(16, 17, 15, 18, 3, 4, 8, 7)[seq_len(n_shapes)],
                                         name = shape_by)
  }
  p
}
