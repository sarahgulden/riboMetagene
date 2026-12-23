#' Signal profiles around start and stop codons, in transcript coordinates
#'
#' For every sample and read length: cuts a window around the start and/or stop codon of
#' each selected transcript out of the mapped 5' ends, removes sites with too few
#' non-zero positions, normalizes the remaining sites (normalize_mat()), and averages
#' them into one profile. Position 0 is the first nucleotide of the codon; negative
#' positions are towards the 5' end of the transcript. The start and the stop codon can
#' have windows of different sizes.
#'
#' @param mapped Named list of tables from map_to_transcripts() (names = sample_name)
#' @param annot The list from prepare_annotation() (uses its element tx_info)
#' @param readlengths Read lengths to use, e.g. 27:30
#' @param features "start", "stop" or both
#' @param upstream Nucleotides before the codon (towards the 5' end of the transcript). One
#'   number for all features, or a named vector with one value per feature,
#'   e.g. c(start = 25, stop = 100)
#' @param downstream Nucleotides after the codon (towards the 3' end of the transcript).
#'   Same as `upstream`, e.g. c(start = 100, stop = 25)
#' @param min_nonzero A site (one transcript's window) is kept if it has reads at
#'   at least this many positions. The meaning does not depend on the window length.
#' @param threshold Old way to filter: maximum share of zero positions per site. If it
#'   is not NULL it replaces `min_nonzero`. Its meaning changes with the window length
#'   (0.95 means 3 of 53 positions, but 7 of 128).
#' @param common_set If TRUE, use only transcripts that are valid for all requested features,
#'   so start and stop profiles come from the same genes
#' @param samples Optional data frame with sample_name plus experiment columns to add
#' @param verbose If TRUE (default), prints for every feature how many transcripts have a
#'   complete window (and why the others do not), a progress bar over the samples, and one
#'   table per feature (start codon, stop codon) of the sites kept per sample and read length
#' @return A data.frame: sample_name, feature, readlength, position, signal (mean of the
#'   normalized sites), n_sites (number of sites the profile is based on), raw_count
#'   (sum of the raw 5' end counts of these sites at the position), plus experiment columns
#' @export
build_signal_df_tx <- function(mapped, annot, readlengths,
                               features = c("start", "stop"),
                               upstream = c(start = 25, stop = 50),
                               downstream = c(start = 25, stop = 10),
                               min_nonzero = 3, threshold = NULL,
                               common_set = FALSE, samples = NULL, verbose = TRUE) {


  check_annot(annot, "tx_info")
  tx_info <- annot$tx_info

  features <- match.arg(features, several.ok = TRUE)
  if (is.data.frame(mapped)) stop("'mapped' has to be a named list with one table per sample")

  # window of every feature: one number for all features, or a named vector (one per feature)
  window_value <- function(x, feat, arg) {
    if (!is.numeric(x) || anyNA(x) || any(x < 0)) {
      stop("'", arg, "' has to be a number >= 0 (or a named vector of them)", call. = FALSE)
    }
    if (length(x) == 1 && is.null(names(x))) return(x)
    if (!feat %in% names(x)) {
      stop("'", arg, "' has no value for '", feat, "'. Use one number or a named vector, ",
           "e.g. c(start = 25, stop = 100)", call. = FALSE)
    }
    x[[feat]]
  }

  win <- list()
  for (feat in features) {
    up   <- window_value(upstream, feat, "upstream")
    down <- window_value(downstream, feat, "downstream")
    len  <- up + 3 + down                              # the codon itself is 3 nt
    win[[feat]] <- list(up = up, down = down, len = len,
                        positions = seq(-up, length.out = len))
  }

  # Filter rule. normalize_mat() only knows a share of zero positions. We do the
  # "at least min_nonzero positions with reads" filter ourselves and pass a threshold
  # that lies halfway between "min_nonzero" and "min_nonzero - 1" non-zero positions,
  # so that normalize_mat() removes nothing more. It depends on the window length.
  if (is.null(threshold)) {
    if (!is.numeric(min_nonzero) || length(min_nonzero) != 1 || min_nonzero < 1) {
      stop("'min_nonzero' has to be a single number >= 1")
    }
    min_n <- min_nonzero
  } else {
    min_n <- 0                                         # old behaviour: normalize_mat() decides
  }
  thr_pass <- function(len) {
    if (is.null(threshold)) 1 - (min_nonzero - 0.5) / len else threshold
  }

  rule <- if (min_n > 0) paste0("reads at >= ", min_n, " positions") else paste0("zero share < ", threshold)

  # 1. sites whose whole window lies inside the transcript structure
  #    start: needs `upstream` nt of 5' UTR and `downstream` nt of CDS after the codon
  #    stop:  needs `upstream` nt of CDS before the codon and `downstream` nt of 3' UTR
  #    (cds_len runs to the end of the stop codon)
  sites <- list()
  why   <- list()      # why transcripts have no complete window (for the message)
  if ("start" %in% features) {
    up <- win$start$up
    down <- win$start$down
    keep <- tx_info$utr5_len >= up & tx_info$cds_len >= 3 + down
    sites$start <- data.frame(transcript_id = tx_info$transcript_id[keep],
                              win_start = tx_info$utr5_len[keep] + 1L - up)
    why$start <- paste0("5' UTR < ", up, " nt: ", sum(tx_info$utr5_len < up),
                        ", CDS < ", 3 + down, " nt: ", sum(tx_info$cds_len < 3 + down))
  }
  if ("stop" %in% features) {
    up <- win$stop$up
    down <- win$stop$down
    stop_first <- tx_info$utr5_len + tx_info$cds_len - 2L          # first nt of the stop codon
    keep <- tx_info$cds_len >= up + 3 & tx_info$utr3_len >= down
    sites$stop <- data.frame(transcript_id = tx_info$transcript_id[keep],
                             win_start = stop_first[keep] - up)
    why$stop <- paste0("CDS < ", up + 3, " nt: ", sum(tx_info$cds_len < up + 3),
                       ", 3' UTR < ", down, " nt: ", sum(tx_info$utr3_len < down))
  }

  if (common_set && length(sites) > 1) {
    common <- Reduce(intersect, lapply(sites, function(s) s$transcript_id))
    sites  <- lapply(sites, function(s) s[s$transcript_id %in% common, ])
  }
  if (verbose) {
    for (feat in names(sites)) {
      say(feat, " codon: ", nrow(sites[[feat]]), " of ", nrow(tx_info),
          " transcripts have a complete window",
          if (common_set && length(sites) > 1) " [restricted to the common set]" else "",
          ". Too short: ", why[[feat]], " (a transcript can be too short in both)\n", sep = "")
    }
  }

  # number of sites kept per sample and read length, one table per feature (for the summary)
  kept_tab <- lapply(names(sites), function(feat) {
    matrix(0L, nrow = length(mapped), ncol = length(readlengths),
           dimnames = list(names(mapped), readlengths))
  })
  names(kept_tab) <- names(sites)

  # 2. one profile per sample, feature and read length
  all_rows <- list()
  pb <- if (verbose) utils::txtProgressBar(min = 0, max = length(mapped), style = 3) else NULL
  for (i in seq_along(mapped)) {
    name <- names(mapped)[i]
    tab <- mapped[[name]]
    tab <- tab[tab$readlength %in% readlengths, ]

    for (feat in names(sites)) {
      s <- sites[[feat]]
      w <- win[[feat]]                                         # window of this feature

      # row of every mapped 5' end in the site matrix, and its column in the window
      row <- match(tab$transcript_id, s$transcript_id)       # NA = transcript has no valid window
      col <- tab$tx_pos - s$win_start[row] + 1
      ok  <- !is.na(row) & col >= 1 & col <= w$len
      t_ok <- data.frame(row = row[ok], col = col[ok],
                         readlength = tab$readlength[ok], count = tab$count[ok])

      for (rl in readlengths) {
        t_rl <- t_ok[t_ok$readlength == rl, ]

        # matrix: rows = sites, columns = positions in the window, values = 5' end counts
        mat <- matrix(0, nrow = nrow(s), ncol = w$len)
        mat[cbind(t_rl$row, t_rl$col)] <- t_rl$count
        label <- paste(name, feat, rl, sep = " | ")

        # keep sites with reads at enough positions (independent of the window length)
        mat <- mat[rowSums(mat > 0) >= max(min_n, 1), , drop = FALSE]
        if (nrow(mat) == 0) next

        mat_norm <- normalize_mat(mat, threshold = thr_pass(w$len), label = label, verbose = FALSE)
        n_kept   <- if (is.null(mat_norm)) 0 else nrow(mat_norm)
        if (n_kept == 0) next
        kept_tab[[feat]][name, as.character(rl)] <- n_kept

        # with min_nonzero, normalize_mat() must not remove any site
        if (min_n > 0 && n_kept != nrow(mat)) {
          warning("normalize_mat() removed sites that min_nonzero kept: n_sites and raw_count ",
                  "may not match (", label, ")")
        }

        all_rows[[paste(name, feat, rl)]] <- data.frame(
          sample_name = name, feature = feat, readlength = rl,
          position = w$positions, signal = colMeans(mat_norm),
          n_sites = nrow(mat_norm), raw_count = colSums(mat),
          stringsAsFactors = FALSE
        )
      }
    }
    if (verbose) utils::setTxtProgressBar(pb, i)
  }
  if (verbose) close(pb)

  # one table per feature: rows = samples, columns = read lengths
  if (verbose) {
    n_window <- vapply(sites, nrow, integer(1))
    say("\nSites kept per sample and read length (", rule, ")\n", sep = "")
    for (feat in names(sites)) {
      m <- kept_tab[[feat]]
      rownames(m) <- shorten_names(rownames(m))
      names(dimnames(m)) <- c("sample", "read length")     # labels the rows and the columns
      say("\n", if (feat == "start") "Start codon" else "Stop codon",
          " (", n_window[[feat]], " transcripts with a complete window)\n", sep = "")
      say_table(m)
    }
  }

  df <- do.call(rbind, all_rows)
  if (is.null(df)) stop("No profile could be built: no site has enough reads", call. = FALSE)
  rownames(df) <- NULL

  # 3. add the experiment columns (tissue, timepoint, ...) if given
  if (!is.null(samples)) {
    meta <- samples[, setdiff(colnames(samples), c("filepath", "filename")), drop = FALSE]
    df <- merge(df, meta, by = "sample_name")
  }
  df
}
