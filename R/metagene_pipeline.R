#' Run the full Ribo-seq metagene pipeline
#'
#' From 5' end tables to P-site-corrected profiles around start and stop codons: maps the 5'
#' ends to transcripts, builds the profiles, finds the P-site offset of every read length,
#' checks the periodicity in the CDS, and applies the correction.
#'
#' The read length checks are printed as a suggestion. By default, the read lengths you give are
#' used as they are; with select = TRUE only the suggested ones are used.
#'
#' @param counts Named list of 5' end tables (from extract_5prime() or read_5prime_tables()),
#'   or tables that were already mapped with map_to_transcripts() (this skips the slowest step)
#' @param annot Output of prepare_annotation() (a list with exons_tx and tx_info)
#' @param readlengths The read lengths to use, e.g. 27:29. A first run with more candidates
#'   (e.g. 26:32) shows which ones pass the checks.
#' @param samples Optional data frame with sample_name plus your experiment columns. They are
#'   added to the results. Needed if offset_by names such a column.
#' @param offset_by Which samples share their offsets: NULL (default) = all samples, one offset
#'   per read length; "sample_name" = every sample its own offsets; another column of `samples`
#'   (e.g. "library_prep") = one set of offsets per group
#' @param select If TRUE, use only the suggested read lengths instead of all of `readlengths`
#' @param min_agree,min_frame0 Passed to select_readlengths()
#' @param features "start", "stop" or both. "start" is always needed for the offsets.
#' @param upstream,downstream Nucleotides before and after the codon in the profiles. One number
#'   for both codons, or a named vector, e.g. upstream = c(start = 25, stop = 100)
#' @param threshold Old way to filter, passed to build_signal_df_tx(): maximum share of zero
#'   positions per site. If it is set, it replaces `min_nonzero`
#' @param min_nonzero A site is kept if its window has reads at at least this many positions
#'   (default 3), whatever the window length
#' @param common_set Passed to build_signal_df_tx()
#' @param skip_codons Passed to psite_frames(): codons skipped at both ends of the CDS
#' @param trim_edges If TRUE, keep only corrected positions that every sample and read length
#'   covers (separately for the start and the stop window)
#' @param keep_mapped If TRUE, the mapped tables are returned too (they are large)
#' @return A list with
#'   \item{corrected}{profiles of the used read lengths with position_corrected}
#'   \item{offsets}{offsets of all read lengths (with the votes in attr "peaks")}
#'   \item{periodicity}{periodicity score per sample and read length}
#'   \item{frames}{P-sites per frame, sample and read length}
#'   \item{signal}{profiles of all read lengths, before the correction}
#'   \item{readlengths}{the read lengths that were used}
#'   \item{suggested}{the read lengths that passed the checks}
#'   \item{mapped}{only if keep_mapped = TRUE}
#' @export
metagene_pipeline <- function(counts, annot, readlengths, samples = NULL,
                              offset_by = NULL,
                              select = FALSE, min_agree = 0.9, min_frame0 = 0.8,
                              features = c("start", "stop"),
                              upstream = 25, downstream = 25,
                              min_nonzero = 3, threshold = NULL, common_set = FALSE,
                              skip_codons = 5, trim_edges = TRUE,
                              keep_mapped = FALSE) {

  # 0. check the input before the slow steps start
  if (missing(readlengths)) {
    stop("Please choose the read lengths, e.g. readlengths = 27:29. A first run with more ",
         "candidates (e.g. 26:32) shows which ones pass the checks.", call. = FALSE)
  }
  if (is.data.frame(counts)) {
    stop("'counts' has to be a named list with one table per sample", call. = FALSE)
  }
  check_annot(annot, c("exons_tx", "tx_info"))
  features <- match.arg(features, c("start", "stop"), several.ok = TRUE)
  if (!"start" %in% features) {
    stop("The offsets come from the start codon, so 'features' has to include \"start\"",
         call. = FALSE)
  }
  if (!is.null(samples)) {
    absent <- setdiff(names(counts), samples$sample_name)
    if (length(absent) > 0) {
      stop("These samples are missing in 'samples': ", paste(absent, collapse = ", "),
           call. = FALSE)
    }
  }
  need <- setdiff(offset_by, "sample_name")
  if (length(need) > 0 && (is.null(samples) || !all(need %in% colnames(samples)))) {
    stop("offset_by = ", paste(need, collapse = ", "),
         ": these columns have to be in `samples`", call. = FALSE)
  }

  # 1. 5' ends -> transcript coordinates (skipped if the tables are already mapped)
  cat("##### Step 1/5: mapping 5' ends to transcripts #####\n")
  if (all(c("transcript_id", "tx_pos") %in% colnames(counts[[1]]))) {
    cat("The tables are already mapped, skipping\n")
    mapped <- counts
  } else {
    mapped <- map_to_transcripts(counts, annot)
  }

  # 2. profiles around the codons, for all the read lengths you gave
  cat("##### Step 2/5: signal profiles #####\n")
  signal_df <- build_signal_df_tx(mapped, annot, readlengths = readlengths,
                                  features = features, upstream = upstream,
                                  downstream = downstream, min_nonzero = min_nonzero, threshold = threshold,
                                  common_set = common_set, samples = samples)

  # 3. P-site offsets (the samples vote; shared, per group or per sample)
  cat("##### Step 3/5: P-site offsets #####\n")
  offsets <- find_psite_offsets(signal_df, offset_by = offset_by)

  # 4. periodicity: in which frame of the CDS do the P-sites fall?
  cat("##### Step 4/5: periodicity in the CDS #####\n")
  frames <- psite_frames(mapped, annot, offsets, skip_codons = skip_codons,
                         samples = samples)
  score  <- periodicity_score(frames)

  # 5. suggestion, your choice of read lengths, and the correction
  cat("##### Step 5/5: read lengths and correction #####\n")
  suggested <- select_readlengths(offsets, score, min_agree = min_agree, min_frame0 = min_frame0)

  if (select) {
    use_rl <- suggested
    if (length(use_rl) == 0) {
      stop("No read length passed the checks. Try lower values for min_agree / min_frame0, ",
           "or select = FALSE.", call. = FALSE)
    }
  } else {
    use_rl <- intersect(readlengths, offsets$readlength)
    cat("Using the read lengths you chose:", paste(use_rl, collapse = ", "), "\n")
    weak <- setdiff(use_rl, suggested)
    if (length(weak) > 0) {
      cat("Note: read length(s)", paste(weak, collapse = ", "),
          "did not pass the checks above. Leave them out of `readlengths` if you do not want them.\n")
    }
  }

  offsets_use  <- offsets[offsets$readlength %in% use_rl, ]
  corrected_df <- apply_psite_correction(signal_df[signal_df$readlength %in% use_rl, ],
                                         offsets_use, trim_edges = trim_edges)
  corrected_df <- corrected_df[!is.na(corrected_df$position_corrected), ]
  rownames(corrected_df) <- NULL

  result <- list(corrected = corrected_df, offsets = offsets, periodicity = score,
                 frames = frames, signal = signal_df, readlengths = use_rl,
                 suggested = suggested)
  if (keep_mapped) result$mapped <- mapped

  cat("Done.\n")
  result
}
