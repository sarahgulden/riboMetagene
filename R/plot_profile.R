#' Plot the profile from region_profile()
#'
#' Metagene: one line per group, the dashed line is the CDS level (1), Ribo-seq and RNA-seq in
#' two panels. Transcript view: one bar per nucleotide, coloured by the frame relative to the
#' start codon, the UTRs are shaded grey, one panel per group and assay (and one column per
#' transcript if there are several).
#'
#' @param prof Table from region_profile()
#' @return A ggplot object, which can be extended with + ggplot2::...
#' @export
plot_profile <- function(prof) {

  need <- c("group", "assay", "region", "position", "value")
  miss <- setdiff(need, colnames(prof))
  if (length(miss) > 0) {
    stop("'prof' has to be the table from region_profile(). Missing column(s): ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
  if ("frame" %in% colnames(prof)) plot_profile_transcript(prof) else plot_profile_metagene(prof)
}

plot_profile_metagene <- function(prof) {
  pos_of <- function(r) prof$position[prof$region == r]
  borders <- c(max(pos_of("5UTR")), max(pos_of("CDS"))) + 0.5            # between the regions
  centre  <- sapply(c("5UTR", "CDS", "3UTR"), function(r) mean(range(pos_of(r))))

  p <- ggplot2::ggplot(prof, ggplot2::aes(x = .data$position, y = .data$value,
                                          colour = .data$group, group = .data$group)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_vline(xintercept = borders, linetype = "dotted", colour = "grey50") +
    ggplot2::geom_line(linewidth = 0.7, na.rm = TRUE) +
    ggplot2::scale_x_continuous(breaks = centre, labels = c("5' UTR", "CDS", "3' UTR")) +
    ggplot2::labs(x = NULL, y = "Density relative to the CDS", colour = NULL) +
    ggplot2::theme_bw()
  if (length(unique(prof$assay)) > 1) {
    p <- p + ggplot2::facet_grid(assay ~ ., scales = "free_y")
  }
  p
}

plot_profile_transcript <- function(prof) {
  # panel label: the group, plus the assay only if Ribo-seq and RNA-seq are both in the table
  both  <- length(unique(prof$assay)) > 1
  label <- if (both) paste(prof$group, prof$assay) else as.character(prof$group)
  prof$panel <- factor(label, levels = unique(label))
  tids <- unique(as.character(prof$transcript_id))

  # per transcript: grey background for the UTRs and dotted lines at the start and end of the CDS
  utr <- list()
  cds <- list()
  for (t in tids) {
    d <- prof[prof$transcript_id == t & prof$panel == levels(prof$panel)[1], ]   # one profile is enough
    for (r in c("5UTR", "3UTR")) {
      p <- d$position[d$region == r]
      if (length(p) > 0) utr[[paste(t, r)]] <- data.frame(transcript_id = t, xmin = min(p) - 0.5,
                                                          xmax = max(p) + 0.5)
    }
    p <- d$position[d$region == "CDS"]
    cds[[t]] <- data.frame(transcript_id = t, x = c(min(p) - 0.5, max(p) + 0.5))
  }
  utr <- do.call(rbind, utr)
  cds <- do.call(rbind, cds)

  p <- ggplot2::ggplot(prof, ggplot2::aes(x = .data$position, y = .data$value, fill = .data$frame))
  if (!is.null(utr)) {
    p <- p + ggplot2::geom_rect(data = utr, inherit.aes = FALSE, fill = "grey90",
                                ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                             ymin = -Inf, ymax = Inf))
  }
  p <- p +
    ggplot2::geom_col(width = 1, na.rm = TRUE) +
    ggplot2::geom_vline(data = cds, inherit.aes = FALSE, ggplot2::aes(xintercept = .data$x),
                        linetype = "dotted", colour = "grey40") +
    ggplot2::scale_fill_manual(values = c("0" = "#D55E00", "1" = "#56B4E9", "2" = "#009E73")) +
    ggplot2::labs(x = "Position on the transcript (nt)", y = "cpm", fill = "Frame") +
    ggplot2::theme_bw()

  if (length(tids) == 1) {
    p <- p + ggplot2::facet_wrap(~ panel, ncol = 1, scales = "free_y") + ggplot2::labs(title = tids)
  } else {
    p <- p + ggplot2::facet_grid(panel ~ transcript_id, scales = "free")
  }
  p
}
