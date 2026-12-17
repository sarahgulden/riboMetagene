#' Plot the translation efficiency
#'
#' Without 'transcript': one box per sample (or group) of the log2 TE of all transcripts that
#' have a TE. The dashed line is a TE of 1 (log2 TE = 0).
#'
#' With 'transcript': the gene view. For each given transcript, the Ribo-seq cpm, the RNA-seq
#' cpm and the log2 TE are shown per sample. The cpm are shown for all samples; the log2 TE
#' is missing (not drawn) in samples where one of the two libraries has too few counts.
#'
#' @param te The table from translation_efficiency()
#' @param x Column of te for the x axis (default "sample_name"; a column such as "label"
#'   or "months" is easier to read)
#' @param color_by Optional column of te for the colour, for example "tissue"
#' @param transcript Optional transcript ID(s) for the gene view
#' @return A ggplot object, which can be extended with + ggplot2::...
#' @export
plot_te <- function(te, x = "sample_name", color_by = NULL, transcript = NULL) {

  if (!is.null(transcript)) return(plot_te_transcript(te, transcript, x, color_by))

  need <- c("log2_te", x, color_by)
  miss <- setdiff(need, colnames(te))
  if (length(miss) > 0) {
    stop("'te' has to be the table from translation_efficiency(). Missing column(s): ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
  d <- te[!is.na(te$log2_te), ]
  if (nrow(d) == 0) stop("No transcript has a TE.", call. = FALSE)

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data[[x]], y = .data$log2_te)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3) +
    ggplot2::labs(x = NULL, y = "log2 TE (Ribo-seq / RNA-seq, CDS)") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  if (!is.null(color_by)) p <- p + ggplot2::aes(fill = .data[[color_by]])
  p
}

# Gene view: Ribo-seq cpm, RNA-seq cpm and log2 TE of single transcripts per sample
plot_te_transcript <- function(te, transcript, x, color_by) {

  need <- c("transcript_id", "ribo_cpm", "rna_cpm", "log2_te", x, color_by)
  miss <- setdiff(need, colnames(te))
  if (length(miss) > 0) {
    stop("'te' has to be the table from translation_efficiency(). Missing column(s): ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
  absent <- setdiff(transcript, te$transcript_id)
  if (length(absent) == length(transcript)) {
    stop("None of the transcripts is in 'te': ", paste(absent, collapse = ", "), call. = FALSE)
  }
  if (length(absent) > 0) {
    warning("Not in 'te': ", paste(absent, collapse = ", "), call. = FALSE)
  }
  d <- te[te$transcript_id %in% transcript, ]

  # long table: one row per sample, transcript and measure (the three panels)
  lv   <- c("Ribo-seq (cpm)", "RNA-seq (cpm)", "log2 TE")
  base <- d[, unique(c("transcript_id", x, color_by)), drop = FALSE]
  long <- rbind(cbind(base, measure = lv[1], value = d$ribo_cpm),
                cbind(base, measure = lv[2], value = d$rna_cpm),
                cbind(base, measure = lv[3], value = d$log2_te))
  long$measure       <- factor(long$measure, levels = lv)
  long$transcript_id <- factor(long$transcript_id, levels = intersect(transcript, d$transcript_id))

  zero <- data.frame(measure = factor(lv[3], levels = lv), yintercept = 0)   # TE of 1

  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data[[x]], y = .data$value)) +
    ggplot2::geom_hline(data = zero, ggplot2::aes(yintercept = .data$yintercept),
                        linetype = "dashed", colour = "grey50", inherit.aes = FALSE) +
    ggplot2::geom_point(size = 2, na.rm = TRUE,
                        position = ggplot2::position_jitter(width = 0.1, height = 0)) +
    ggplot2::facet_grid(measure ~ transcript_id, scales = "free_y") +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  if (!is.null(color_by)) p <- p + ggplot2::aes(colour = .data[[color_by]])
  p
}
