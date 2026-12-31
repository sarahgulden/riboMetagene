#' Profiles around your own sites, compared with controls, ready to plot
#'
#' Runs the whole workflow for sites in the CDS: keeps the sites that are far enough from the ends
#' of the CDS (optionally one per transcript), makes in-frame controls for them, builds the
#' profiles around the sites and around the controls, and applies the P-site correction. The
#' result can be given to plot_metagene() with color_by = "set".
#'
#' @param mapped Named list of tables from map_to_transcripts()
#' @param sites Your sites: a table with the columns chr, pos and strand (or a GRanges of 1-nt
#'   ranges), in the same genome assembly as the annotation. Other columns are kept. They are
#'   mapped to the transcripts here (see map_sites_to_transcripts()). A table that is already
#'   mapped (with transcript_id and tx_pos) is used as it is
#' @param annot The list from prepare_annotation()
#' @param offsets Offsets from find_psite_offsets() (res$offsets of the pipeline). Only the
#'   read lengths in `readlengths` are used
#' @param readlengths Read lengths to use, e.g. 27:29
#' @param samples Optional data frame with sample_name plus experiment columns. Needed for pool_by
#' @param set Name of the real sites in the column `set` (e.g. "m6A"). The controls are called
#'   "control"
#' @param feature Name in the column `feature` (the panel). Default "site"
#' @param upstream,downstream,min_nonzero,align,pool_by See build_signal_df_sites()
#' @param cds_margin Sites, and the controls, have to be more than this many nt away from both ends
#'   of the CDS (default 45)
#' @param one_per_transcript If TRUE, keep one random site per transcript (see one_site_per_transcript())
#' @param per_site Number of controls per site, default 20 (see make_control_sites())
#' @param trim_edges Passed to apply_psite_correction()
#' @param seed Seed for the random choices (sites per transcript, controls)
#' @param verbose Print the summary tables of the profiles
#' @return A list with
#'   \item{corrected}{profiles of the sites and the controls with position_corrected (column `set`
#'     tells them apart)}
#'   \item{signal}{the same profiles before the correction}
#'   \item{sites}{the sites that were used}
#'   \item{controls}{the control sites}
#'   \item{readlengths}{the read lengths that were used}
#' @export
site_profiles <- function(mapped, sites, annot, offsets, readlengths, samples = NULL,
                          set = "sites", feature = "site",
                          upstream = 45, downstream = 20, min_nonzero = 3,
                          cds_margin = 45, align = c("site", "codon"),
                          one_per_transcript = FALSE, per_site = 20,
                          pool_by = NULL, trim_edges = TRUE, seed = 1, verbose = TRUE) {

  check_annot(annot, "tx_info")
  align <- match.arg(align)

  no_offset <- setdiff(readlengths, offsets$readlength)
  if (length(no_offset) > 0) {
    stop("No offset for read length(s) ", paste(no_offset, collapse = ", "),
         ". Use the offsets of a run that included them.", call. = FALSE)
  }

  # 1. the sites that are used, and their controls (made from exactly these sites)
  say("##### Step 1/4: sites and controls #####\n")

  # sites in genomic coordinates are mapped to the transcripts here; a table from
  # map_sites_to_transcripts() is used as it is
  if (is.data.frame(sites) && all(c("transcript_id", "tx_pos") %in% colnames(sites))) {
    say("The sites are already mapped to transcripts\n")
    sites_tx <- sites
  } else {
    check_annot(annot, c("exons_tx", "tx_info"))
    sites_tx <- map_sites_to_transcripts(sites, annot)
  }

  if (one_per_transcript) {
    sites_use <- one_site_per_transcript(sites_tx, annot, regions = "CDS",
                                         cds_margin = cds_margin, seed = seed)
  } else {
    sites_use <- filter_sites(sites_tx, annot$tx_info, regions = "CDS",
                              cds_margin = cds_margin, set = set)
  }
  ctrl <- make_control_sites(sites_use, annot, per_site = per_site,
                             margin = cds_margin, seed = seed)

  # 2. + 3. profiles around the sites and around the controls (already filtered, so no filter here)
  say("##### Step 2/4: profiles around the sites #####\n")
  sig_sites <- build_signal_df_sites(mapped, sites_use, annot, readlengths = readlengths,
                                     upstream = upstream, downstream = downstream,
                                     min_nonzero = min_nonzero, feature = feature, set = set,
                                     regions = NULL, cds_margin = 0, align = align,
                                     pool_by = pool_by, samples = samples, verbose = verbose)
  say("##### Step 3/4: profiles around the controls #####\n")
  sig_ctrl  <- build_signal_df_sites(mapped, ctrl, annot, readlengths = readlengths,
                                     upstream = upstream, downstream = downstream,
                                     min_nonzero = min_nonzero, feature = feature, set = "control",
                                     regions = NULL, cds_margin = 0, align = align,
                                     pool_by = pool_by, samples = samples, verbose = verbose)
  signal <- rbind(sig_sites, sig_ctrl)

  # 4. P-site correction of both sets with the same offsets
  say("##### Step 4/4: P-site correction #####\n")
  offsets_use <- offsets[offsets$readlength %in% readlengths, ]
  corrected   <- apply_psite_correction(signal, offsets_use, trim_edges = trim_edges)
  corrected   <- corrected[!is.na(corrected$position_corrected), ]
  rownames(corrected) <- NULL

  say("Done.\n")
  list(corrected = corrected, signal = signal, sites = sites_use, controls = ctrl,
       readlengths = readlengths)
}
