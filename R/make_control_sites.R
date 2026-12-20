#' Control sites for CDS sites: same transcript, same frame
#'
#' For every site in the CDS, picks positions in the same transcript that are a multiple of 3
#' nt away (so they lie in the same frame as the site), between `min_shift` and `max_shift` nt
#' away, at least `margin` nt inside the CDS, and not on a real site. The controls keep the
#' expression level of the transcripts and the 3-nt rhythm of the CDS, so a profile around the
#' real sites can be compared with them. They are not matched for the nucleotide.
#'
#' @param sites_tx Data frame from map_sites_to_transcripts() with tx_info (needs site_id,
#'   transcript_id, tx_pos, cds_pos and region)
#' @param annot The list from prepare_annotation() (uses its element tx_info)
#' @param per_site Number of controls per site (fewer if there are not enough positions)
#' @param min_shift,max_shift Distance of the controls from the site in nt
#' @param margin Controls must be more than this many nt away from both ends of the CDS
#' @param seed Seed of the random choice
#' @return A data frame with site_id (the site's id plus _c1, _c2, ...), site_of (the real
#'   site), transcript_id, tx_pos, cds_pos, region and frame
#' @export
make_control_sites <- function(sites_tx, annot, per_site = 10, min_shift = 30,
                               max_shift = 300, margin = 45, seed = 1) {

  check_annot(annot, "tx_info")
  tx_info <- annot$tx_info

  absent <- setdiff(c("site_id", "transcript_id", "tx_pos", "cds_pos", "region"), colnames(sites_tx))
  if (length(absent) > 0) {
    stop("Column(s) missing in 'sites_tx': ", paste(absent, collapse = ", "),
         ". Use map_sites_to_transcripts() with tx_info.", call. = FALSE)
  }
  cds <- sites_tx[sites_tx$region == "CDS", , drop = FALSE]
  if (nrow(cds) == 0) stop("There are no sites in the CDS", call. = FALSE)

  i       <- match(cds$transcript_id, tx_info$transcript_id)
  cds_len <- tx_info$cds_len[i]

  # shifts that keep the frame: multiples of 3, at least min_shift away, in both directions
  shifts <- seq(-max_shift, max_shift)
  shifts <- shifts[shifts %% 3 == 0 & abs(shifts) >= min_shift]

  set.seed(seed)
  rows <- lapply(seq_len(nrow(cds)), function(k) {
    ok <- cds$cds_pos[k] + shifts > margin & cds$cds_pos[k] + shifts <= cds_len[k] - margin
    candidates <- shifts[ok]
    if (length(candidates) == 0) return(NULL)
    pick <- candidates[sample.int(length(candidates), min(per_site, length(candidates)))]
    data.frame(site_of = cds$site_id[k], transcript_id = cds$transcript_id[k],
               tx_pos = cds$tx_pos[k] + pick, stringsAsFactors = FALSE)
  })
  ctrl <- do.call(rbind, rows)
  if (is.null(ctrl)) stop("No control position fits into the CDS", call. = FALSE)

  # no control on a real site (of any region)
  on_real <- paste(ctrl$transcript_id, ctrl$tx_pos) %in% paste(sites_tx$transcript_id, sites_tx$tx_pos)
  ctrl <- ctrl[!on_real, , drop = FALSE]

  j <- match(ctrl$transcript_id, tx_info$transcript_id)
  ctrl$site_id <- paste0(ctrl$site_of, "_c", stats::ave(seq_along(ctrl$site_of), ctrl$site_of,
                                                        FUN = seq_along))
  ctrl$cds_pos <- ctrl$tx_pos - tx_info$utr5_len[j]
  ctrl$region  <- "CDS"
  ctrl$frame   <- (ctrl$cds_pos - 1) %% 3
  ctrl <- ctrl[, c("site_id", "site_of", "transcript_id", "tx_pos", "cds_pos", "region", "frame")]
  rownames(ctrl) <- NULL

  say("Made ", nrow(ctrl), " control sites for ", length(unique(ctrl$site_of)), " of ",
      nrow(cds), " CDS sites (same frame, ", min_shift, " to ", max_shift, " nt away)\n", sep = "")
  ctrl
}
