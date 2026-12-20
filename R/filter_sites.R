# internal: keeps the sites in the chosen regions and, for sites in the CDS, those that are more
# than `cds_margin` nt away from both ends of the CDS (the same rule that make_control_sites()
# uses for the controls)
filter_sites <- function(sites_tx, tx_info, regions = "CDS", cds_margin = 15, set = "sites") {

  # 1. only the sites in the chosen regions (ribosomes translate the CDS)
  if (!is.null(regions)) {
    if (!all(regions %in% c("5UTR", "CDS", "3UTR"))) {
      stop("'regions' has to be one or more of \"5UTR\", \"CDS\", \"3UTR\", or NULL", call. = FALSE)
    }
    if (!"region" %in% colnames(sites_tx)) {
      stop("'sites_tx' has no column 'region'. Map the sites with ",
           "map_sites_to_transcripts(sites, annot), or use regions = NULL to use all sites.",
           call. = FALSE)
    }
    n_before <- nrow(sites_tx)
    sites_tx <- sites_tx[sites_tx$region %in% regions, , drop = FALSE]
    say(set, ": ", nrow(sites_tx), " of ", n_before, " sites are in ",
        paste(regions, collapse = " / "), "\n", sep = "")
    if (nrow(sites_tx) == 0) stop("No site is in the chosen regions", call. = FALSE)
  }

  # 2. sites in the CDS must not be too close to the start or the stop codon
  #    (skipped for a table without cds_pos, and not applied to sites outside the CDS)
  if (!is.null(cds_margin) && cds_margin > 0 && all(c("region", "cds_pos") %in% colnames(sites_tx))) {
    in_cds <- sites_tx$region %in% "CDS"
    if (any(in_cds)) {
      j      <- match(sites_tx$transcript_id, tx_info$transcript_id)
      inside <- sites_tx$cds_pos > cds_margin & sites_tx$cds_pos <= tx_info$cds_len[j] - cds_margin
      inside <- !in_cds | (!is.na(inside) & inside)
      say(set, ": ", sum(in_cds & inside), " of ", sum(in_cds), " CDS sites are more than ",
          cds_margin, " nt away from both ends of the CDS\n", sep = "")
      sites_tx <- sites_tx[inside, , drop = FALSE]
      if (nrow(sites_tx) == 0) stop("No site is far enough from the ends of the CDS", call. = FALSE)
    }
  }
  sites_tx
}
