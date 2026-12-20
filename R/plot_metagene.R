#' Plot the corrected metagene profiles by group
#'
#' Shows the P-site-corrected profiles around the start and stop codon (one panel per feature).
#' For every sample, the read lengths are averaged (each read length counts equally), then the
#' samples of each group are averaged. A group is made of the samples that have the same values
#' in `color_by` and `facet_by`; all other columns are ignored, so samples that differ only in a
#' column that is not named there are averaged together. With verbose = TRUE the number of
#' samples per group is printed. Position 0 is the first nucleotide of the codon; grid lines
#' mark every codon (3 nt).
#'
#' @param corrected Data frame from apply_psite_correction() (res$corrected of the pipeline).
#'   Needs the experiment columns used in color_by and facet_by.
#' @param features Only show these features ("start", "stop"). NULL = all in `corrected`
#' @param readlengths Only use these read lengths. NULL = all in `corrected`
#' @param color_by Column whose values are drawn in different colours (e.g. "timepoint").
#'   Numbers are sorted as numbers. NULL = one group
#' @param facet_by Column(s) that split the panels into rows (e.g. "tissue"). "readlength"
#'   shows the read lengths separately instead of averaging them
#' @param show_samples If TRUE, draw every sample as a thin line behind the group mean, default FALSE
#' @param tick_step Distance between the labelled ticks (nt)
#' @param legend_key Symbol in the legend: "line" (default) or "point" (a dot)
#' @param xlab Label of the x axis. By default "Position relative to codon" for start/stop
#'   features and "Position relative to site" for anything else (e.g. m6A sites)
#' @param verbose If TRUE (default), print how many samples are averaged in each group
#' @param value "signal" (default, normalized profiles) or "raw_count" (5' end read counts).
#'   Raw counts are added up over the read lengths of a sample and then averaged over the
#'   samples of a group. Use it for a single site, where normalization hides the read number
#' @return A ggplot object
#' @export
plot_metagene <- function(corrected, features = NULL, readlengths = NULL,
                          color_by = NULL, facet_by = NULL,
                          show_samples = FALSE, tick_step = NULL, verbose = TRUE,
                          legend_key = c("line", "point"), xlab = NULL, value = c("signal", "raw_count")) {

  value <- match.arg(value)
  legend_key <- match.arg(legend_key)

  needed <- unique(c("sample_name", "feature", "readlength", "position_corrected", value,
                     color_by, facet_by))
  absent <- setdiff(needed, colnames(corrected))
  if (length(absent) > 0) {
    stop("Column(s) not found in `corrected`: ", paste(absent, collapse = ", "),
         ". Did you pass `samples`?", call. = FALSE)
  }
  if (length(color_by) > 1) stop("color_by has to be a single column", call. = FALSE)

  d <- corrected[!is.na(corrected$position_corrected), ]
  if (!is.null(features))    d <- d[d$feature %in% features, ]
  if (!is.null(readlengths)) d <- d[d$readlength %in% readlengths, ]
  if (nrow(d) == 0) stop("No rows left after selecting features and read lengths", call. = FALSE)

  # how many samples are averaged in each group? (a group = same color_by and facet_by values)
  if (verbose) {
    id_cols        <- unique(c(color_by, setdiff(facet_by, "readlength")))
    one_per_sample <- unique(d[c("sample_name", id_cols)])
    if (length(id_cols) == 0) {
      counts <- data.frame(group = "all samples", n_samples = nrow(one_per_sample))
    } else {
      counts <- stats::aggregate(one_per_sample["sample_name"], by = one_per_sample[id_cols],
                                 FUN = length)
      names(counts)[ncol(counts)] <- "n_samples"
      counts <- counts[do.call(order, counts[id_cols]), ]
    }
    say("Samples averaged per group:\n")
    say_table(counts, row.names = FALSE)
    # profiles around codons or sites: how many sites stand behind a line?
    if ("n_sites" %in% colnames(d)) {
      by_cols <- unique(c("sample_name", "feature", id_cols))
      per_s   <- stats::aggregate(d["n_sites"], by = d[by_cols], FUN = mean)   # mean over read lengths
      grp     <- unique(c(id_cols, "feature"))
      agg     <- function(f) stats::aggregate(per_s["n_sites"], by = per_s[grp], FUN = f)
      sites_tab <- agg(stats::median)
      names(sites_tab)[ncol(sites_tab)] <- "median_sites"
      sites_tab$min_sites <- agg(min)$n_sites
      sites_tab$max_sites <- agg(max)$n_sites
      sites_tab[c("median_sites", "min_sites", "max_sites")] <-
        round(sites_tab[c("median_sites", "min_sites", "max_sites")])
      sites_tab <- sites_tab[do.call(order, sites_tab[grp]), ]
      say("Sites per profile (over the samples of a group):\n")
      say_table(sites_tab, row.names = FALSE)
    }
  }

  # 1. per sample: average over the read lengths (unless they are shown separately)
  sample_cols <- unique(c("sample_name", "feature", "position_corrected",
                          intersect("readlength", facet_by), color_by,
                          setdiff(facet_by, "readlength")))
  # per sample: signal is averaged over the read lengths, raw counts are added up
  # (the total number of reads of the sample at that position)
  per_sample <- stats::aggregate(d[value], by = d[sample_cols],
                                 FUN = if (value == "raw_count") sum else mean)

  # 2. per group: average over the samples
  group_cols <- setdiff(sample_cols, "sample_name")
  per_group  <- stats::aggregate(per_sample[value], by = per_sample[group_cols], FUN = mean)

  # colour groups (numbers are sorted as numbers); the same levels in both tables
  group_levels <- if (is.null(color_by)) {
    "all samples"
  } else if (is.numeric(d[[color_by]])) {
    sort(unique(d[[color_by]]))
  } else {
    sort(unique(as.character(d[[color_by]])))
  }
  make_group <- function(x) {
    if (is.null(color_by)) factor(rep("all samples", nrow(x)), levels = group_levels)
    else factor(x[[color_by]], levels = group_levels)
  }
  per_sample$group <- make_group(per_sample)
  per_group$group  <- make_group(per_group)
  per_sample$x <- per_sample$position_corrected
  per_sample$y <- per_sample[[value]]
  per_group$x  <- per_group$position_corrected
  per_group$y  <- per_group[[value]]

  # x axis label: codon for start/stop features, site for your own sites
  if (is.null(xlab)) {
    xlab <- if (any(corrected$feature %in% c("start", "stop"))) {
      "Position relative to codon (nt, P-site corrected)"
    } else {
      "Position relative to site (nt, P-site corrected)"
    }
  }

  p <- ggplot2::ggplot(per_group, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$group))
  if (show_samples) {
    p <- p + ggplot2::geom_line(data = per_sample, ggplot2::aes(group = .data$sample_name),
                                linewidth = 0.3, alpha = 0.35, show.legend = FALSE)
  }

  x_scale <- if (is.null(tick_step)) {
    ggplot2::scale_x_continuous()                       # ggplot chooses the ticks
  } else {
    ggplot2::scale_x_continuous(
      breaks       = function(x) seq(ceiling(x[1] / tick_step) * tick_step, floor(x[2]), by = tick_step),
      minor_breaks = function(x) seq(ceiling(x[1]), floor(x[2]), by = 1))
  }

  p <- p +
    ggplot2::geom_line(linewidth = 0.9,
                       key_glyph = if (legend_key == "point") "point" else "path")  +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted") +
    x_scale +
    ggplot2::facet_grid(stats::as.formula(paste(if (is.null(facet_by)) "." else paste(facet_by, collapse = " + "),
                                                "~ feature")),
                        scales = "free_x", space = "free_x",
                        labeller = ggplot2::labeller(.rows = ggplot2::label_both,
                                                     .cols = ggplot2::label_value)) +
    ggplot2::labs(x = xlab,
                  y = if (value == "raw_count") "P-site reads (summed over read lengths)" else "Mean normalized signal", colour = color_by) +
    ggplot2::theme_classic(base_size = 12)

  if (is.null(color_by)) {
    p <- p + ggplot2::scale_colour_manual(values = "grey30", guide = "none")
  } else {
    p <- p + ggplot2::scale_colour_viridis_d(end = 0.9)
    if (legend_key == "point") {
      # larger dots in the legend
      p <- p + ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 4)))
    }
  }
  p
}
