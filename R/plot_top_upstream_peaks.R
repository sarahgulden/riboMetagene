#' Plot the start-codon profiles used for the offset vote
#'
#' One thin line per sample showing the mean normalized signal upstream of
#' the start codon, one panel per read length. The dashed line marks the
#' position that wins the vote (the most common highest peak across samples,
#' ties go to the more negative position); it is also given in the panel title.
#' With \code{offset_by}, the vote is done per group, and every group gets its
#' own dashed line in its colour. Lines that peak at the same place mean the
#' samples agree.
#'
#' @param signal_df Signal table from \code{build_signal_df_tx()}
#'   (\code{res$signal} of the pipeline).
#' @param readlengths Optional vector of read lengths to show.
#' @param offset_by Optional column(s) of the sample table (must be in
#'   \code{signal_df}), the same as \code{offset_by} in
#'   \code{find_psite_offsets()}: the samples of a group vote together and are
#'   drawn in one colour, e.g. "tissue".
#' @param value "signal" (default, as used by the vote) or "raw_count".
#' @param from Optional left limit of the positions shown, e.g. -20.
#' @param tick_step Distance between the labelled ticks (nt). A grid line is drawn
#'   at every nucleotide.
#' @param ncol Number of panel columns (e.g. 2 for wider panels).
#' @return A ggplot object.
#' @export
plot_top_upstream_peaks <- function(signal_df, readlengths = NULL, offset_by = NULL,
                                    value = c("signal", "raw_count"), from = NULL,
                                    tick_step = NULL, ncol = NULL) {
  value <- match.arg(value)

  absent <- setdiff(offset_by, names(signal_df))
  if (length(absent) > 0) {
    stop("offset_by column(s) not found in signal_df: ", paste(absent, collapse = ", "))
  }
  if (!is.null(readlengths)) {
    signal_df <- signal_df[signal_df$readlength %in% readlengths, ]
  }

  # the winning positions come from the vote table, so plot and table always agree
  tab     <- peak_vote_table(signal_df, offset_by = offset_by, value = value, from = from)
  winners <- tab[tab$winner, ]
  rls     <- sort(unique(winners$readlength))

  # group label of every row (one colour per group); same order in the titles and the legend
  winners$group <- group_factor(winners, offset_by)
  winners       <- winners[order(winners$readlength, winners$group), ]

  # panel titles: read length and the winning offset(s)
  panel_labels <- sapply(rls, function(rl) {
    w <- winners[winners$readlength == rl, ]
    if (is.null(offset_by)) {
      paste0(rl, " nt (offset ", w$position, ")")
    } else {
      paste0(rl, " nt (", paste0(w$group, ": ", w$position, collapse = ", "), ")")
    }
  })

  # upstream part of the start window only
  df <- signal_df[signal_df$feature == "start" & signal_df$position < 0 &
                    signal_df$readlength %in% rls, ]
  if (!is.null(from)) df <- df[df$position >= from, ]
  df$y     <- df[[value]]
  df$panel <- factor(panel_labels[match(df$readlength, rls)], levels = panel_labels)
  df$group <- group_factor(df, offset_by)

  winners$panel <- factor(panel_labels[match(winners$readlength, rls)], levels = panel_labels)
  winners$xint  <- winners$position

  x_scale <- if (is.null(tick_step)) {
    ggplot2::scale_x_continuous()                       # ggplot chooses the ticks
  } else {
    ggplot2::scale_x_continuous(
      breaks       = function(x) seq(ceiling(x[1] / tick_step) * tick_step, floor(x[2]), by = tick_step),
      minor_breaks = function(x) seq(ceiling(x[1]), floor(x[2]), by = 1))
  }

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$position, y = .data$y,
                                        group = .data$sample_name, colour = .data$group)) +
    ggplot2::geom_line(alpha = 0.6, linewidth = 0.4) +
    ggplot2::geom_vline(data = winners, ggplot2::aes(xintercept = .data$xint, colour = .data$group),
                        linetype = "dashed", inherit.aes = FALSE) +
    ggplot2::facet_wrap(~ panel, ncol = ncol) +
    # labelled ticks every tick_step nt, grid lines at every nucleotide
    x_scale +
    ggplot2::labs(x = "Position relative to start codon (nt)",
                  y = if (value == "signal") "Mean normalized signal" else "Raw read count",
                  colour = if (is.null(offset_by)) NULL else paste(offset_by, collapse = "_")) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = 7))

  if (is.null(offset_by)) p <- p + ggplot2::scale_colour_manual(values = "grey30", guide = "none")
  p
}
