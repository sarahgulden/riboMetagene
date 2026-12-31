#' Plot the votes for the P-site offset
#'
#' Bar graph of the table from peak_vote_table(): one panel per read length, the position of
#' the highest upstream peak (the offset) on the x axis and the number of samples that voted
#' for it on the y axis. The number is written on the bar. The panel title gives the winning
#' offset (of every group, if `offset_by` was used), so you can see directly whether the groups
#' agree. Without groups, the winning position is orange and the others are grey. With the
#' groups of `offset_by`, every group has its own colour; the winning bar of each group has the
#' full colour and the other bars are pale. A grid line marks every nucleotide; the bars of different groups at the
#' same position stand next to each other on the same line.
#'
#' @param votes The table from peak_vote_table()
#' @param ncol Number of panel columns (default 2)
#' @param tick_step Distance between the labelled ticks of the x axis (nt). NULL (default) =
#'   chosen automatically, only whole positions
#' @return A ggplot object, which can be extended with + ggplot2::...
#' @export
plot_peak_votes <- function(votes, ncol = 2, tick_step = NULL) {

  base <- c("readlength", "position", "n_samples", "share", "winner")
  check_columns(votes, base, "votes", "peak_vote_table")

  # the columns that are not in the fixed set are the offset_by columns
  group_cols <- setdiff(colnames(votes), base)
  d <- votes
  d$group <- group_factor(d, group_cols)

  # panel titles: read length and the winning offset (of every group)
  rls <- sort(unique(d$readlength))
  panel_labels <- vapply(rls, function(rl) {
    w <- d[d$readlength == rl & d$winner, ]
    w <- w[order(w$group), ]                            # same order as in the legend
    if (length(group_cols) == 0) {
      paste0(rl, " nt (offset ", w$position[1], ")")
    } else {
      paste0(rl, " nt (", paste0(w$group, ": ", w$position, collapse = ", "), ")")
    }
  }, character(1))
  d$panel <- factor(panel_labels[match(d$readlength, rls)], levels = panel_labels)

  if (length(group_cols) == 0) {
    # one group: the winner in orange, the other positions grey
    d$status <- factor(ifelse(d$winner, "winner", "other"), levels = c("winner", "other"))
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$position, y = .data$n_samples, fill = .data$status)) +
      ggplot2::geom_col(width = 0.8) +
      ggplot2::geom_text(ggplot2::aes(label = .data$n_samples), vjust = -0.4, size = 3, colour = "grey20") +
      ggplot2::scale_fill_manual(values = c(winner = "#E8801A", other = "grey70"), name = NULL)
  } else {
    # several groups: one colour per group, the winner of each group in full colour, the others pale
    d$status <- factor(ifelse(d$winner, "winner", "other"), levels = c("winner", "other"))
    dodge <- ggplot2::position_dodge(width = 0.9)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$position, y = .data$n_samples,
                                         fill = .data$group, group = .data$group)) +
      ggplot2::geom_col(ggplot2::aes(alpha = .data$status), width = 0.9, position = dodge) +
      ggplot2::geom_text(ggplot2::aes(label = .data$n_samples), vjust = -0.4, size = 3,
                         colour = "grey20", position = dodge) +
      ggplot2::scale_alpha_manual(values = c(winner = 1, other = 0.35), name = NULL) +
      ggplot2::labs(fill = paste(group_cols, collapse = "_"))
  }

  x_scale <- if (is.null(tick_step)) {
    ggplot2::scale_x_continuous(                        # ticks chosen by R, whole positions only
      breaks       = function(x) { b <- pretty(x); b[b == round(b)] },
      minor_breaks = function(x) seq(ceiling(x[1]), floor(x[2]), by = 1))
  } else {
    ggplot2::scale_x_continuous(
      breaks       = function(x) seq(ceiling(x[1] / tick_step) * tick_step, floor(x[2]), by = tick_step),
      minor_breaks = function(x) seq(ceiling(x[1]), floor(x[2]), by = 1))
  }

  p +
    ggplot2::facet_wrap(~ panel, ncol = ncol, labeller = ggplot2::label_wrap_gen(40)) +
    # labelled ticks every tick_step nt, a grid line at every nucleotide
    x_scale +
    ggplot2::scale_y_continuous(
      breaks = function(lims) { b <- pretty(lims); b[b == round(b)] },
      expand = ggplot2::expansion(mult = c(0, 0.12))) +
    ggplot2::labs(x = "Position of the highest peak = offset (nt)", y = "Number of samples") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = 8),
                   panel.grid.major.x = ggplot2::element_line(colour = "grey85"),
                   panel.grid.minor.x = ggplot2::element_line(colour = "grey92"),
                   panel.grid.minor.y = ggplot2::element_blank())
}
