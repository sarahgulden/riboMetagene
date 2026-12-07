#' Keep one random site per transcript
#'
#' Sites in the same transcript are not independent: their windows can overlap and one highly
#' expressed transcript with many sites would count many times. This keeps one randomly chosen
#' site for every transcript, from the sites that build_signal_df_sites() would use (same
#' `regions` and `cds_margin`). Use the result for both the controls and the profiles.
#'
#' @param sites_tx Data frame from map_sites_to_transcripts()
#' @param annot The list from prepare_annotation() (uses its element tx_info)
#' @param regions,cds_margin As in build_signal_df_sites()
#' @param seed Seed of the random choice
#' @return The rows of `sites_tx` that were chosen (same columns, original order)
#' @export
one_site_per_transcript <- function(sites_tx, annot, regions = "CDS", cds_margin = 15, seed = 1) {

  check_annot(annot, "tx_info")
  s <- filter_sites(sites_tx, annot$tx_info, regions, cds_margin, set = "sites")

  # one random row for every transcript
  set.seed(seed)
  rows_by_tx <- split(seq_len(nrow(s)), s$transcript_id)
  chosen     <- vapply(rows_by_tx, function(rows) rows[sample.int(length(rows), 1)], integer(1))
  s <- s[sort(chosen), , drop = FALSE]
  rownames(s) <- NULL

  cat("Kept one site for each of ", nrow(s), " transcripts (from ",
      length(unlist(rows_by_tx)), " sites)\n", sep = "")
  s
}
