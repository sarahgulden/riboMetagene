#' Signal profiles around single-nucleotide sites, in transcript coordinates
#'
#' Like build_signal_df_tx(), but the windows are centred on your own sites (for example m6A
#' sites from map_sites_to_transcripts()) and not on the start or stop codon. Position 0 is the
#' site. A site is only used if its whole window lies inside the transcript. Several sites in
#' one transcript are fine: a 5' end that lies in several windows counts in each of them.
#'
#' @param mapped Named list of tables from map_to_transcripts() (names = sample_name)
#' @param sites_tx Data frame with the columns site_id, transcript_id and tx_pos (for example
#'   from map_sites_to_transcripts() or make_control_sites())
#' @param annot The list from prepare_annotation() (uses its element tx_info)
#' @param readlengths Read lengths to use, e.g. 27:29
#' @param upstream,downstream Nucleotides before and after the site
#' @param min_nonzero A site is kept if it has reads at at least this many positions
#' @param feature Value of the column `feature` in the output (e.g. "site"). Use the same
#'   value for sets that you want to show in the same panel
#' @param set Value of the column `set` in the output (e.g. "m6A" or "control"). Use it as
#'   color_by in plot_metagene()
#' @param regions Which sites to use: "CDS" (default), "5UTR", "3UTR", or several of them. Needs
#'   the column `region` in `sites_tx`, which map_sites_to_transcripts() always adds.
#'   NULL = use all sites, whatever their region (also for a table without a `region` column)
#' @param cds_margin Sites in the CDS are only used if they are more than this many nt away
#'   from both ends of the CDS (default 25 = the default window, so the window stays inside the
#'   CDS). Use the same value as `margin` in make_control_sites(). 0 or NULL = no limit. Only
#'   sites with a `cds_pos` are checked
#' @param align Where position 0 is. "site" (default): the site itself, window of
#'   upstream + 1 + downstream nt. "codon": the first nucleotide of the codon that contains the
#'   site, window of upstream + 3 + downstream nt, like the profiles around the start and stop
#'   codon. All windows then have the same phase, and the site itself lies at position 0, 1 or 2.
#'   Needs CDS sites with a `frame` column (map_sites_to_transcripts() and make_control_sites()
#'   add it). Use the same value for the sites and their controls
#' @param pool_by Column(s) of `samples`. NULL (default) = one profile per sample. With e.g.
#'   c("tissue", "timepoint"), the 5' end counts of all samples with the same values in these
#'   columns are added up (per read length) before the sites are filtered and normalized, and
#'   the profile of the group is returned with the group as sample_name (e.g. "Kidney_3"). Use
#'   it if single samples have too few reads. Samples with more reads weigh more. Pooled profiles
#'   work with shared offsets, or with offsets per group if the offset_by column is in pool_by
#'   (not with offsets per sample)
#' @param samples Optional data frame with sample_name plus experiment columns to add. Needed
#'   for pool_by
#' @param verbose If TRUE, prints one table with the number of sites kept per sample (or
#'   group) and read length
#' @return A data.frame: sample_name, feature, set, readlength, position, signal, n_sites,
#'   n_transcripts (number of different transcripts of these sites), n_samples (samples added
#'   up in the profile), raw_count, plus experiment columns
#' @export
build_signal_df_sites <- function(mapped, sites_tx, annot, readlengths,
                                  upstream = 45, downstream = 20,
                                  min_nonzero = 3, feature = "site", set = "sites",
                                  regions = "CDS", cds_margin = 45,
                                  align = c("site", "codon"), pool_by = NULL,
                                  samples = NULL, verbose = TRUE) {

  check_annot(annot, "tx_info")
  tx_info <- annot$tx_info
  align <-match.arg(align)

  if (is.data.frame(mapped)) stop("'mapped' has to be a named list with one table per sample")
  absent <- setdiff(c("site_id", "transcript_id", "tx_pos"), colnames(sites_tx))
  if (length(absent) > 0) {
    stop("Column(s) missing in 'sites_tx': ", paste(absent, collapse = ", "), call. = FALSE)
  }
  if (!is.numeric(min_nonzero) || length(min_nonzero) != 1 || min_nonzero < 1) {
    stop("'min_nonzero' has to be a single number >= 1")
  }

  # what is one profile? One sample, or all samples that share the values in pool_by
  if (is.null(pool_by)) {
    units     <- stats::setNames(as.list(names(mapped)), names(mapped))   # unit -> its samples
    unit_meta <- NULL
  } else {
    if (is.null(samples) || !all(pool_by %in% colnames(samples))) {
      stop("pool_by = ", paste(pool_by, collapse = ", "),
           ": these columns have to be in `samples`", call. = FALSE)
    }
    missing_s <- setdiff(names(mapped), samples$sample_name)
    if (length(missing_s) > 0) {
      stop("These samples are missing in 'samples': ", paste(missing_s, collapse = ", "),
           call. = FALSE)
    }
    meta  <- samples[match(names(mapped), samples$sample_name), pool_by, drop = FALSE]
    label <- do.call(paste, c(unname(as.list(meta)), sep = "_"))           # e.g. "Kidney_3"
    units     <- split(names(mapped), label)
    unit_meta <- unique(data.frame(sample_name = label, meta, stringsAsFactors = FALSE))
  }

  # only the sites in the chosen regions, and not too close to the ends of the CDS
  sites_tx <- filter_sites(sites_tx, tx_info, regions, cds_margin, set)

  # where is position 0? The site itself, or the first nucleotide of the codon that contains it
  if (align == "codon") {
    if (!"frame" %in% colnames(sites_tx) || anyNA(sites_tx$frame)) {
      stop("align = \"codon\" needs sites in the CDS with a `frame` column. ",
           "Use map_sites_to_transcripts() and regions = \"CDS\".", call. = FALSE)
    }
    sites_tx$anchor <- sites_tx$tx_pos - sites_tx$frame
    core <- 3                                          # the codon is 3 nt
  } else {
    sites_tx$anchor <- sites_tx$tx_pos
    core <- 1                                          # the site itself is 1 nt
  }
  win_len   <- upstream + core + downstream
  positions <- seq(-upstream, length.out = win_len)
  # threshold for normalize_mat() halfway between min_nonzero and min_nonzero - 1 positions,
  # so that it removes nothing more than the min_nonzero filter
  thr_pass  <- 1 - (min_nonzero - 0.5) / win_len

  # 1. sites whose whole window lies inside the transcript
  i       <- match(sites_tx$transcript_id, tx_info$transcript_id)
  tx_len  <- tx_info$utr5_len[i] + tx_info$cds_len[i] + tx_info$utr3_len[i]
  fits    <- !is.na(i) & sites_tx$anchor - upstream >= 1 &
    sites_tx$anchor + core - 1 + downstream <= tx_len
  s       <- sites_tx[fits, c("site_id", "transcript_id", "tx_pos", "anchor"), drop = FALSE]
  say(set, ": ", nrow(s), " of ", nrow(sites_tx), " sites have a complete window\n", sep = "")
  if (nrow(s) == 0) stop("No site has a complete window", call. = FALSE)
  per_tx <- table(s$transcript_id)
  say(set, ": ", nrow(s), " sites in ", length(per_tx),
      " transcripts (most sites in one transcript: ", max(per_tx), ")\n", sep = "")
  s$win_start <- s$anchor - upstream

  # one range per window; transcripts play the role of chromosomes
  tx_levels <- unique(s$transcript_id)
  win_gr <- GenomicRanges::GRanges(
    seqnames = factor(s$transcript_id, levels = tx_levels),
    ranges   = IRanges::IRanges(start = s$win_start, width = win_len)
  )

  # 2. one profile per unit (sample or group of samples) and read length
  all_rows <- list()
  kept_tab <- matrix(0L, nrow = length(units), ncol = length(readlengths),
                     dimnames = list(names(units), readlengths))   # sites kept (for the summary)

  for (u in names(units)) {

    # count matrices of the unit, one per read length: rows = sites, columns = positions around
    # the site, values = 5' end counts, added up over the samples of the unit
    mats <- lapply(readlengths, function(rl) matrix(0, nrow = nrow(s), ncol = win_len))
    names(mats) <- readlengths

    for (name in units[[u]]) {
      tab <- mapped[[name]]
      tab <- tab[tab$readlength %in% readlengths & tab$transcript_id %in% tx_levels, ]

      # which windows contain each 5' end? (one end can lie in several windows)
      gr <- GenomicRanges::GRanges(
        seqnames = factor(tab$transcript_id, levels = tx_levels),
        ranges   = IRanges::IRanges(start = tab$tx_pos, width = 1)
      )
      hits <- IRanges::findOverlaps(gr, win_gr)
      q <- S4Vectors::queryHits(hits)       # row of the mapped table
      w <- S4Vectors::subjectHits(hits)     # window = row of the site matrix
      t_ok <- data.frame(row = w, col = tab$tx_pos[q] - s$win_start[w] + 1,
                         readlength = tab$readlength[q], count = tab$count[q])

      for (rl in readlengths) {
        t_rl <- t_ok[t_ok$readlength == rl, ]
        mat  <- matrix(0, nrow = nrow(s), ncol = win_len)
        mat[cbind(t_rl$row, t_rl$col)] <- t_rl$count
        mats[[as.character(rl)]] <- mats[[as.character(rl)]] + mat
      }
    }

    for (rl in readlengths) {
      mat   <- mats[[as.character(rl)]]
      label <- paste(u, set, rl, sep = " | ")

      # keep sites with reads at enough positions
      keep_rows <- which(rowSums(mat > 0) >= min_nonzero)
      mat <- mat[keep_rows, , drop = FALSE]
      if (nrow(mat) == 0) next

      mat_norm <- normalize_mat(mat, threshold = thr_pass, label = label, verbose = FALSE)
      if (is.null(mat_norm) || nrow(mat_norm) == 0) next
      kept_tab[u, as.character(rl)] <- nrow(mat_norm)

      all_rows[[paste(u, rl)]] <- data.frame(
        sample_name = u, feature = feature, set = set, readlength = rl,
        position = positions, signal = colMeans(mat_norm),
        n_sites = nrow(mat_norm),
        n_transcripts = length(unique(s$transcript_id[keep_rows])),
        n_samples = length(units[[u]]),
        raw_count = colSums(mat),
        stringsAsFactors = FALSE
      )
    }
  }

  # one summary table instead of one line per sample and read length
  if (verbose) {
    say(set, ": sites kept per ", if (is.null(pool_by)) "sample" else "group",
        " and read length (of ", nrow(s), ", reads at >= ", min_nonzero, " positions)\n", sep = "")
    shown <- kept_tab                                        # copy for printing only
    if (is.null(pool_by)) rownames(shown) <- shorten_names(rownames(shown))
    say_table(shown)
  }

  df <- do.call(rbind, all_rows)
  if (is.null(df)) stop("No profile could be built: no site has enough reads", call. = FALSE)
  rownames(df) <- NULL

  # 3. add the experiment columns (tissue, timepoint, ...): of the group if pooled
  if (!is.null(pool_by)) {
    df <- merge(df, unit_meta, by = "sample_name")
  } else if (!is.null(samples)) {
    meta <- samples[, setdiff(colnames(samples), c("filepath", "filename")), drop = FALSE]
    df <- merge(df, meta, by = "sample_name")
  }
  df
}
