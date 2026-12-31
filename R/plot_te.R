#' Plot the translation efficiency
#'
#' Three views of the table from translation_efficiency():
#'
#' * `type = "box"` (default), without 'transcript': one box per sample (or group) of the
#'   log2 TE of all transcripts that have a TE. The dashed line is a TE of 1 (log2 TE = 0).
#'
#' * `type = "box"`, with 'transcript': the gene view. For each given transcript, the
#'   Ribo-seq cpm, the RNA-seq cpm and the log2 TE are shown per sample. The cpm are shown
#'   for all samples; the log2 TE is missing (not drawn) in samples where one of the two
#'   libraries has too few counts.
#'
#' * `type = "scatter"`: one panel per sample (or group, see `facet_by`) with the RNA-seq cpm on the x axis
#'   and the Ribo-seq cpm on the y axis (both log scale), one dot per transcript. Dots on the
#'   dashed diagonal have a TE of 1; dots above it have a higher TE, dots below a lower TE.
#'   The solid line is the median TE of the panel, the dotted lines are `fold`-fold higher and
#'   lower than the median. Dots beyond the dotted lines are coloured. This is descriptive,
#'   there is no statistical test. If a panel holds several samples (for example all replicates
#'   of a time point), the cpm of each transcript are averaged over the samples in which it
#'   has a TE.
#'
#' @param te The table from translation_efficiency(), optionally with the additional column gene_name.
#' @param group_by Column(s) of te that define one position on the x axis (box only), e.g.
#'   "label" (one position per sample), "tissue" or c("tissue", "months"). Samples with the
#'   same values share a position. Default "sample_name"
#' @param color_by Optional column of te for the color, for example "tissue" (box only). Numbers
#'   are treated as groups, not as a scale
#' @param shape_by Optional column of te for the shape of the points in the gene view
#'   (type = "box" with `transcript`), e.g. a replicate number, to tell the samples of one group
#'   apart. At most 8 different values. Ignored (with a warning) in the other views
#' @param transcript Optional transcript ID(s). Box type: the gene view of these transcripts.
#'   Scatter type: these transcripts are marked and labelled, together with every transcript
#'   that has a name in a column `gene_name` of 'te' (the name is used as the label).
#' @param type "box" (default) or "scatter"
#' @param fold Scatter plot: fold change relative to the median TE that counts as higher or
#'   lower (default 2)
#' @param facet_by Scatter plot: column(s) of te that define one panel, e.g. "tissue" or
#'   c("tissue", "months"). Samples with the same values share a panel. NULL (default) = one
#'   panel per sample. Ignored (with a warning) in the box views
#' @return A ggplot object, which can be extended with + ggplot2::...
#' @export
plot_te <- function(te, group_by = "sample_name", color_by = NULL, shape_by = NULL,
                    transcript = NULL, type = c("box", "scatter"), fold = 2,
                    facet_by = NULL) {

  type <- match.arg(type)
  if (!is.null(shape_by) && (type == "scatter" || is.null(transcript))) {
    warning("'shape_by' is only used in the gene view (type = \"box\" with 'transcript').",
            call. = FALSE)
  }
  if (type == "scatter") {
    if (!missing(group_by)) {
      stop("The scatter plot has no groups on the x axis. Use 'facet_by' for its panels, ",
           "for example facet_by = \"tissue\".", call. = FALSE)
    }
    return(plot_te_scatter(te, if (is.null(facet_by)) "sample_name" else facet_by, fold, transcript))
  }
  if (!is.null(facet_by)) {
    warning("'facet_by' is only used in the scatter plot (type = \"scatter\").", call. = FALSE)
  }
  if (!is.null(transcript)) return(plot_te_transcript(te, transcript, group_by, color_by, shape_by))

  check_columns(te, "log2_te", "te", "translation_efficiency", own = c(group_by, color_by))
  d <- te[!is.na(te$log2_te), ]
  if (nrow(d) == 0) stop("No transcript has a TE.", call. = FALSE)

  # x position and fill are groups, also if the columns hold numbers (months)
  d$group <- group_factor(d, group_by)
  if (!is.null(color_by)) d$colour_var <- factor(d[[color_by]])

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$group, y = .data$log2_te)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3) +
    ggplot2::labs(x = NULL, y = "log2 TE (Ribo-seq / RNA-seq, CDS)") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  if (!is.null(color_by)) {
    p <- p + ggplot2::aes(fill = .data$colour_var) + ggplot2::labs(fill = color_by)
  }
  p
}

# Name shown for transcripts: the 'gene_name' column of te if there is one (and it is not
# empty for that transcript), otherwise the transcript ID
tx_names <- function(te, ids) {
  nm <- as.character(ids)
  if ("gene_name" %in% colnames(te)) {
    g  <- as.character(te$gene_name[match(ids, te$transcript_id)])
    nm <- ifelse(is.na(g) | g == "", nm, g)
  }
  nm
}



# Scatter plot: Ribo-seq cpm against RNA-seq cpm, one panel per sample or group
plot_te_scatter <- function(te, facet_by, fold, transcript) {

  check_columns(te, c("transcript_id", "ribo_cpm", "rna_cpm", "log2_te"), "te",
                "translation_efficiency", own = facet_by)
  if (!is.numeric(fold) || length(fold) != 1 || is.na(fold) || fold <= 1) {
    stop("'fold' has to be one number above 1, for example 2", call. = FALSE)
  }

  # only transcripts that have a TE (enough counts in both libraries)
  d <- te[!is.na(te$log2_te), ]
  if (nrow(d) == 0) stop("No transcript has a TE.", call. = FALSE)
  d$panel <- group_factor(d, facet_by)

  # one dot per transcript and panel: with several samples in a panel, average the cpm
  key <- paste(d$panel, d$transcript_id, sep = "|")
  if (anyDuplicated(key) > 0) {
    d <- stats::aggregate(cbind(ribo_cpm, rna_cpm) ~ panel + transcript_id, data = d, FUN = mean)
  }
  d <- d[, c("panel", "transcript_id", "ribo_cpm", "rna_cpm")]
  d$panel <- droplevels(d$panel)

  # TE of every dot, median TE of the panel, and higher / lower than the median by 'fold'
  d$log2_te <- log2(d$ribo_cpm / d$rna_cpm)
  med       <- tapply(d$log2_te, d$panel, stats::median)
  d$rel     <- d$log2_te - as.numeric(med[as.character(d$panel)])
  cut       <- log2(fold)
  d$status  <- ifelse(d$rel >= cut, "higher TE", ifelse(d$rel <= -cut, "lower TE", "similar"))
  d$status  <- factor(d$status, levels = c("higher TE", "lower TE", "similar"))
  d <- d[order(d$status == "similar", decreasing = TRUE), ]   # coloured dots are drawn on top

  # lines per panel (on the log10 axes a TE is a shift of the diagonal) and the counts
  lims <- range(c(d$ribo_cpm, d$rna_cpm))
  ln   <- data.frame(panel = factor(names(med), levels = levels(d$panel)),
                     med10 = as.numeric(med) * log10(2))
  n_all  <- as.integer(table(d$panel))
  n_up   <- as.integer(tapply(d$status == "higher TE", d$panel, sum))
  n_down <- as.integer(tapply(d$status == "lower TE", d$panel, sum))
  cnt <- data.frame(panel = factor(levels(d$panel), levels = levels(d$panel)),
                    x = lims[2], y = lims[1],
                    label = paste0(n_all, " transcripts\nhigher: ", n_up, "   lower: ", n_down))

  nice <- function(b) format(b, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$rna_cpm, y = .data$ribo_cpm, colour = .data$status)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_abline(data = ln, ggplot2::aes(intercept = .data$med10, slope = 1),
                         colour = "black", inherit.aes = FALSE) +
    ggplot2::geom_abline(data = ln, ggplot2::aes(intercept = .data$med10 + log10(fold), slope = 1),
                         linetype = "dotted", colour = "grey30", inherit.aes = FALSE) +
    ggplot2::geom_abline(data = ln, ggplot2::aes(intercept = .data$med10 - log10(fold), slope = 1),
                         linetype = "dotted", colour = "grey30", inherit.aes = FALSE) +
    ggplot2::geom_point(size = 0.4, alpha = 0.35, shape = 16) +
    ggplot2::geom_text(data = cnt, ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
                       hjust = 1, vjust = 0, size = 2.6, colour = "grey20", inherit.aes = FALSE) +
    ggplot2::scale_colour_manual(values = c("higher TE" = "#D55E00", "lower TE" = "#0072B2",
                                            "similar" = "grey65"), name = NULL) +
    ggplot2::scale_x_log10(limits = lims, labels = nice) +
    ggplot2::scale_y_log10(limits = lims, labels = nice) +
    ggplot2::coord_fixed() +
    ggplot2::facet_wrap(~ panel) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2, alpha = 1))) +
    ggplot2::labs(x = "RNA-seq (cpm, CDS)", y = "Ribo-seq (cpm, CDS)",
                  caption = paste0("dashed: TE = 1; solid: median TE; dotted: ", fold,
                                   "-fold higher / lower than the median")) +
    ggplot2::theme_bw() +
    ggplot2::theme(strip.text = ggplot2::element_text(size = 7),
                   panel.grid.minor = ggplot2::element_blank())

  # mark and label: the transcripts given in 'transcript', and every transcript that has a
  # name in the column 'gene_name' of te (if there is one)
  named <- character(0)
  if ("gene_name" %in% colnames(te)) {
    gn    <- as.character(te$gene_name)
    named <- unique(te$transcript_id[!is.na(gn) & gn != ""])
  }
  mark <- union(transcript, named)

  if (length(mark) > 0) {
    absent <- setdiff(mark, d$transcript_id)
    if (length(absent) > 0) {
      warning("Not in the plot (not in 'te', or without a TE): ",
              paste(absent, collapse = ", "), call. = FALSE)
    }
    h <- d[d$transcript_id %in% mark, ]
    if (nrow(h) > 0) {
      h$name <- tx_names(te, h$transcript_id)
      p <- p +
        ggplot2::geom_point(data = h, colour = "black", size = 1.8, alpha = 1) +
        ggplot2::geom_text(data = h, ggplot2::aes(label = .data$name), colour = "black",
                           size = 2.8, vjust = -0.8, check_overlap = TRUE)
    }
  }
  p
}

# Gene view: Ribo-seq cpm, RNA-seq cpm and log2 TE of single transcripts per sample
plot_te_transcript <- function(te, transcript, group_by, color_by, shape_by = NULL) {

  check_columns(te, c("transcript_id", "ribo_cpm", "rna_cpm", "log2_te"), "te",
                "translation_efficiency", own = c(group_by, color_by, shape_by))
  absent <- setdiff(transcript, te$transcript_id)
  if (length(absent) == length(transcript)) {
    stop("None of the transcripts is in 'te': ", paste(absent, collapse = ", "), call. = FALSE)
  }
  if (length(absent) > 0) {
    warning("Not in 'te': ", paste(absent, collapse = ", "), call. = FALSE)
  }
  d <- te[te$transcript_id %in% transcript, ]
  d$name  <- tx_names(te, d$transcript_id)          # panel title: gene name or transcript ID
  d$group <- group_factor(d, group_by)              # x position, also for numbers (months)
  if (!is.null(color_by)) d$colour_var <- factor(d[[color_by]])
  if (!is.null(shape_by)) {
    d$shape_var <- factor(d[[shape_by]])
    n_shapes <- nlevels(d$shape_var)
    if (n_shapes > 8) {
      stop("'", shape_by, "' has ", n_shapes, " different values, but a plot can show at most 8 ",
           "shapes. Use a column with fewer values, e.g. a replicate number (1, 2, 3).", call. = FALSE)
    }
  }

  # long table: one row per sample, transcript and measure (the three panels)
  lv   <- c("Ribo-seq (cpm)", "RNA-seq (cpm)", "log2 TE")
  base <- d[, intersect(c("name", "group", "colour_var", "shape_var"), colnames(d)), drop = FALSE]
  long <- rbind(cbind(base, measure = lv[1], value = d$ribo_cpm),
                cbind(base, measure = lv[2], value = d$rna_cpm),
                cbind(base, measure = lv[3], value = d$log2_te))
  long$measure <- factor(long$measure, levels = lv)
  shown        <- intersect(transcript, d$transcript_id)       # keep the order the user gave
  long$name    <- factor(long$name, levels = unique(tx_names(te, shown)))

  zero <- data.frame(measure = factor(lv[3], levels = lv), yintercept = 0)   # TE of 1

  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$group, y = .data$value)) +
    ggplot2::geom_hline(data = zero, ggplot2::aes(yintercept = .data$yintercept),
                        linetype = "dashed", colour = "grey50", inherit.aes = FALSE) +
    ggplot2::geom_point(size = 2, na.rm = TRUE,
                        position = ggplot2::position_jitter(width = 0.1, height = 0)) +
    ggplot2::facet_grid(measure ~ name, scales = "free_y") +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  if (!is.null(color_by)) {
    p <- p + ggplot2::aes(colour = .data$colour_var) + ggplot2::labs(colour = color_by)
  }
  if (!is.null(shape_by)) {
    p <- p + ggplot2::aes(shape = .data$shape_var) +
      ggplot2::scale_shape_manual(values = c(16, 17, 15, 18, 3, 4, 8, 7)[seq_len(n_shapes)],
                                  name = shape_by)
  }
  p
}
