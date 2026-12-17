#' Plot the dominance of the most abundant transcripts per sample
#'
#' One dot per sample: the share of the CDS counts in the most abundant transcript (upper panel)
#' and in the n most abundant transcripts (lower panel).
#'
#' @param dom Table from transcript_dominance() (what = "summary")
#' @param x Column of dom for the x axis (default "sample_name"; "label" is easier to read)
#' @param color_by Optional column of dom for the colour, for example "tissue"
#' @return A ggplot object, which can be extended with + ggplot2::...
#' @export
plot_dominance <- function(dom, x = "sample_name", color_by = NULL) {

  need <- c("top1_share", "top_n_share", "n_top", x, color_by)
  miss <- setdiff(need, colnames(dom))
  if (length(miss) > 0) {
    stop("'dom' has to be the table from transcript_dominance() (what = \"summary\"). Missing column(s): ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
  lv   <- c("Most abundant transcript", paste("Top", dom$n_top[1], "transcripts"))
  base <- dom[, unique(c(x, color_by)), drop = FALSE]
  long <- rbind(cbind(base, measure = lv[1], share = dom$top1_share),
                cbind(base, measure = lv[2], share = dom$top_n_share))
  long$measure <- factor(long$measure, levels = lv)

  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data[[x]], y = .data$share)) +
    ggplot2::geom_point(size = 2.5, na.rm = TRUE) +
    ggplot2::facet_wrap(~ measure, ncol = 1, scales = "free_y") +
    ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = NULL, y = "Share of the CDS counts (%)") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  if (!is.null(color_by)) p <- p + ggplot2::aes(colour = .data[[color_by]])
  p
}
