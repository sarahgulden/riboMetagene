#' Ribosome density along transcripts: metagene or single transcripts
#'
#' view = "metagene": the 5' UTR, the CDS and the 3' UTR of every transcript are cut into a fixed
#' number of bins (default 10, 50 and 10), so all transcripts end up on one axis. In every
#' transcript, the density of a bin is divided by the mean CDS density of that transcript (so the
#' CDS is about 1 and every transcript has the same weight), then the transcripts are averaged.
#' Only transcripts with at least 'min_cds_counts' CDS counts are used, and a region is only used
#' if it is at least as long as its number of bins. The whole CDS is used (nothing is skipped), so
#' the start and the stop codon are visible.
#'
#' view = "transcript": counts per million (cpm) at every nucleotide of one or several
#' transcripts, with the frame (relative to the start codon) and the region of every position.
#' The cpm are counts per million P-sites in the CDS of the library. All transcripts are done in
#' one pass over the data, so give all transcripts of interest at once.
#'
#' Ribo-seq samples are shifted to the P-site with the offsets, RNA-seq samples (mapped_rna) are
#' used as they are (5' ends), as in region_counts().
#'
#' @param mapped Named list of tables from map_to_transcripts() (Ribo-seq)
#' @param annot The list from prepare_annotation() (uses its element tx_info)
#' @param offsets Offsets from find_psite_offsets() (readlength, peak_position)
#' @param mapped_rna Optional named list from map_to_transcripts(strand = "reverse") (RNA-seq).
#'   Needs 'samples'.
#' @param samples Sample table with the columns "sample_name" and pair_col. If given, only the
#'   samples in it are used (so you can subset it to one tissue).
#' @param view "metagene" (default) or "transcript"
#' @param transcripts Metagene: optional vector of transcript IDs (default all transcripts).
#'   Transcript view: one or several transcript IDs.
#' @param pool_by Optional column(s) of samples; the samples of a group are added up, for
#'   example "tissue" or c("tissue", "months"). Default: one profile per sample.
#' @param pair_col Column of samples with the RNA-seq sample name (default "rna_sample")
#' @param bins Number of bins in the 5' UTR, CDS and 3' UTR (metagene only)
#' @param min_cds_counts Minimum CDS counts of a transcript (default 10, metagene only)
#' @param cores Number of samples processed in parallel (default 1; not on Windows). Every
#'   core needs memory for one mapped table.
#' @param verbose Show a progress bar and a summary (default TRUE)
#' @return A data.frame with group, assay ("Ribo" / "RNA"), region, position, value, plus
#'   n_transcripts and bin (metagene) or transcript_id, cds_pos, frame, n (counts) (transcript view)
#' @export
region_profile <- function(mapped, annot, offsets, mapped_rna = NULL, samples = NULL,
                           view = c("metagene", "transcript"), transcripts = NULL,
                           pool_by = NULL, pair_col = "rna_sample",
                           bins = c(utr5 = 10, cds = 50, utr3 = 10),
                           min_cds_counts = 10, cores = 1, verbose = TRUE) {

  view <- match.arg(view)
  if (is.data.frame(mapped)) stop("'mapped' has to be a named list with one table per sample", call. = FALSE)
  check_annot(annot, "tx_info")
  tx_info <- annot$tx_info

  bins <- as.numeric(bins)
  if (length(bins) != 3 || any(bins < 1)) {
    stop("'bins' needs three numbers: bins in the 5' UTR, the CDS and the 3' UTR.", call. = FALSE)
  }
  if ((!is.null(mapped_rna) || !is.null(pool_by)) && is.null(samples)) {
    stop("'mapped_rna' and 'pool_by' need 'samples'.", call. = FALSE)
  }
  if (!is.null(transcripts)) {
    transcripts <- unique(transcripts)
    absent <- setdiff(transcripts, tx_info$transcript_id)
    if (length(absent) > 0) {
      stop("Not in the annotation: ", paste(utils::head(absent, 5), collapse = ", "), call. = FALSE)
    }
  }
  if (view == "transcript" && length(transcripts) < 1) {
    stop("view = \"transcript\" needs at least one transcript ID in 'transcripts'.", call. = FALSE)
  }
  if (cores > 1 && .Platform$OS.type == "windows") {
    warning("cores > 1 does not work on Windows, using 1 core.", call. = FALSE)
    cores <- 1
  }

  # ---- libraries: which table, which assay, which group ----
  libs <- make_libs(mapped, mapped_rna, samples, pool_by, pair_col)
  use  <- if (is.null(transcripts)) seq_len(nrow(tx_info)) else match(transcripts, tx_info$transcript_id)

  # ---- what is done with one library (returns a small object) ----
  one_lib <- function(i) {
    lib     <- libs[i, ]
    is_ribo <- lib$assay == "Ribo"
    tab <- if (is_ribo) mapped[[lib$name]] else mapped_rna[[lib$name]]
    v   <- fast_rows(tab, tx_info, offsets, lib$name, samples, is_ribo)
    rm(tab)
    if (view == "metagene") {
      if (!is.null(transcripts)) v <- restrict_rows(v, use)
      bin_matrix(v, tx_info, use, bins)
    } else {
      lib_size <- sum(v$count[v$region == 2L])              # library size: P-sites in the CDS
      v <- restrict_rows(v, use)
      list(counts = tx_counts(v, tx_info, use), lib = lib_size)
    }
  }

  if (cores > 1) {
    parts <- parallel::mclapply(seq_len(nrow(libs)), one_lib, mc.cores = cores)
    bad <- vapply(parts, function(x) is.null(x) || inherits(x, "try-error"), logical(1))
    if (any(bad)) {
      stop("Failed for ", sum(bad), " sample(s), probably too little memory. Try fewer cores.",
           call. = FALSE)
    }
  } else {
    parts <- vector("list", nrow(libs))
    pb <- if (verbose) utils::txtProgressBar(min = 0, max = nrow(libs), style = 3) else NULL
    for (i in seq_len(nrow(libs))) {
      if (!is.null(pb)) utils::setTxtProgressBar(pb, i)
      parts[[i]] <- one_lib(i)
    }
    if (!is.null(pb)) close(pb)
  }

  # ---- add the libraries up per assay and group ----
  acc  <- list()
  info <- list()
  for (i in seq_len(nrow(libs))) {
    key <- paste(libs$assay[i], as.character(libs$group[i]), sep = "|")
    info[[key]] <- c(assay = libs$assay[i], group = as.character(libs$group[i]))
    x <- parts[[i]]
    if (is.null(acc[[key]])) {
      acc[[key]] <- x
    } else if (view == "metagene") {
      acc[[key]] <- acc[[key]] + x
    } else {
      a <- acc[[key]]
      acc[[key]] <- list(counts = Map(`+`, a$counts, x$counts), lib = a$lib + x$lib)
    }
  }
  rm(parts)

  # ---- turn the added counts into the result table ----
  out <- list()
  n_used <- c()
  for (key in names(acc)) {
    assay <- info[[key]][["assay"]]
    group <- info[[key]][["group"]]
    if (view == "metagene") {
      res <- finish_metagene(acc[[key]], tx_info[use, ], bins, min_cds_counts)
      out[[key]] <- data.frame(group = group, assay = assay, res$table, stringsAsFactors = FALSE)
      n_used[key] <- res$n_used
    } else {
      a <- acc[[key]]
      for (k in seq_along(use)) {
        tx  <- tx_info[use[k], ]
        pos <- seq_len(tx$tx_length)
        cds_pos <- pos - tx$utr5_len
        cnt <- a$counts[[k]]
        out[[paste(key, k)]] <- data.frame(
          group = group, assay = assay, transcript_id = tx$transcript_id, position = pos,
          cds_pos = cds_pos,
          region = ifelse(cds_pos <= 0, "5UTR", ifelse(cds_pos > tx$cds_len, "3UTR", "CDS")),
          frame = factor((cds_pos - 1) %% 3, levels = 0:2),
          n = cnt,
          value = if (a$lib > 0) cnt / a$lib * 1e6 else rep(NA_real_, length(cnt)),
          stringsAsFactors = FALSE)
      }
    }
  }
  res <- do.call(rbind, out)
  res$group <- droplevels(factor(res$group, levels = levels(libs$group)))
  res$assay <- factor(res$assay, levels = c("Ribo", "RNA"))
  if (view == "metagene") {
    ord <- order(res$assay, res$group, res$position)
  } else {
    res$transcript_id <- factor(res$transcript_id, levels = transcripts)
    ord <- order(res$assay, res$group, res$transcript_id, res$position)
  }
  res <- res[ord, ]
  res$assay <- as.character(res$assay)
  rownames(res) <- NULL

  if (verbose && view == "metagene") {
    message("Metagene: ", stats::median(n_used), " transcripts per profile (median; range ",
            min(n_used), " to ", max(n_used), "), CDS counts >= ", min_cds_counts, ".")
  }
  res
}

# ---------------------------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------------------------

# Which library (table in mapped / mapped_rna), which assay and which group (profile)
make_libs <- function(mapped, mapped_rna, samples, pool_by, pair_col) {
  if (is.null(samples)) {
    return(data.frame(name = names(mapped), assay = "Ribo",
                      group = factor(names(mapped), levels = names(mapped)),
                      stringsAsFactors = FALSE))
  }
  samples <- as.data.frame(samples)
  miss <- setdiff(pool_by, colnames(samples))
  if (length(miss) > 0) stop("Not a column of 'samples': ", paste(miss, collapse = ", "), call. = FALSE)

  ribo   <- as.character(samples$sample_name)
  absent <- setdiff(ribo, names(mapped))
  if (length(absent) > 0) stop("Not in 'mapped': ", paste(absent, collapse = ", "), call. = FALSE)
  libs <- data.frame(name = ribo, assay = "Ribo", pair = ribo, stringsAsFactors = FALSE)

  if (!is.null(mapped_rna)) {
    if (!pair_col %in% colnames(samples)) {
      stop("'samples' needs the column '", pair_col, "' with the paired RNA-seq sample.", call. = FALSE)
    }
    rna    <- as.character(samples[[pair_col]])
    absent <- setdiff(rna, names(mapped_rna))
    if (length(absent) > 0) stop("Not in 'mapped_rna': ", paste(absent, collapse = ", "), call. = FALSE)
    libs <- rbind(libs, data.frame(name = rna, assay = "RNA", pair = ribo, stringsAsFactors = FALSE))
  }

  if (is.null(pool_by)) {
    libs$group <- factor(libs$pair, levels = unique(ribo))          # one profile per sample
  } else {
    ex <- samples[match(libs$pair, samples$sample_name), pool_by, drop = FALSE]
    libs$group <- group_factor(ex, pool_by)                          # RNA gets the group of its pair
  }
  libs
}

# P-site (Ribo-seq) or 5' end (psite = FALSE) of every row, as plain vectors (fast, little memory).
# Same logic as region_counts(): rows without an offset or a transcript, and positions outside the
# transcript, are dropped. region: 1 = 5' UTR, 2 = CDS, 3 = 3' UTR
fast_rows <- function(tab, tx_info, offsets, name, samples, psite) {
  r  <- match(tab$transcript_id, tx_info$transcript_id)      # row of the transcript in tx_info
  ok <- !is.na(r)
  if (psite) {
    off_s <- offsets_for_sample(offsets, name, samples)
    off   <- off_s$peak_position[match(tab$readlength, off_s$readlength)]
    ok    <- ok & !is.na(off)
  }
  idx <- which(ok)
  r   <- r[idx]
  pos <- tab$tx_pos[idx]
  if (psite) pos <- pos - off[idx]                            # P-site on the transcript
  count <- tab$count[idx]
  rm(idx)

  on_tx <- which(pos >= 1 & pos <= tx_info$tx_length[r])
  if (length(on_tx) < length(pos)) {
    r <- r[on_tx]; pos <- pos[on_tx]; count <- count[on_tx]
  }
  cds_pos <- pos - tx_info$utr5_len[r]                        # 1 = first nucleotide of the start codon
  region  <- rep.int(2L, length(r))
  region[cds_pos <= 0] <- 1L
  region[cds_pos > tx_info$cds_len[r]] <- 3L
  list(r = r, pos = pos, cds_pos = cds_pos, region = region, count = count)
}

# keep only the rows of the transcripts in keep_r (rows of tx_info)
restrict_rows <- function(v, keep_r) {
  k <- which(v$r %in% keep_r)
  lapply(v, function(x) x[k])
}

# Counts per transcript (rows) and bin (columns: 5' UTR bins, CDS bins, 3' UTR bins)
bin_matrix <- function(v, tx_info, use, bins) {
  n <- length(use)
  m <- matrix(0, nrow = n, ncol = sum(bins))
  i <- if (identical(use, seq_len(nrow(tx_info)))) v$r else match(v$r, use)   # row in the matrix

  # one region at a time: position inside the region, length of the region, bins of the region
  add_region <- function(s, p, len, nbin, first) {
    ok  <- len >= nbin                                        # regions shorter than their bins are not used
    col <- first + pmin(nbin, pmax(1, ceiling(p / len * nbin)))
    lin <- (col[ok] - 1) * n + i[s][ok]                       # position in the matrix
    if (length(lin) == 0) return(invisible(NULL))
    sums <- rowsum(v$count[s][ok], lin, reorder = FALSE)
    m[as.numeric(rownames(sums))] <<- sums[, 1]
  }
  has_row <- !is.na(i)

  s <- which(v$region == 1L & has_row)
  add_region(s, v$pos[s], tx_info$utr5_len[v$r[s]], bins[1], 0)
  s <- which(v$region == 2L & has_row)
  add_region(s, v$cds_pos[s], tx_info$cds_len[v$r[s]], bins[2], bins[1])
  s <- which(v$region == 3L & has_row)
  add_region(s, v$cds_pos[s] - tx_info$cds_len[v$r[s]], tx_info$utr3_len[v$r[s]], bins[3],
             bins[1] + bins[2])
  m
}

# Counts at every nucleotide of every transcript in 'use' (a list with one vector per transcript)
tx_counts <- function(v, tx_info, use) {
  out <- vector("list", length(use))
  for (k in seq_along(use)) {
    cnt <- numeric(tx_info$tx_length[use[k]])
    sel <- which(v$r == use[k])
    if (length(sel) > 0) {
      s <- rowsum(v$count[sel], v$pos[sel], reorder = FALSE)
      cnt[as.numeric(rownames(s))] <- s[, 1]
    }
    out[[k]] <- cnt
  }
  out
}

# Density per bin relative to the CDS density of the transcript, averaged over the transcripts
finish_metagene <- function(m, tx, bins, min_cds_counts) {
  n  <- nrow(m)
  b5 <- bins[1]; bc <- bins[2]; b3 <- bins[3]
  cds_cols <- (b5 + 1):(b5 + bc)

  binlen <- cbind(matrix(tx$utr5_len / b5, n, b5), matrix(tx$cds_len / bc, n, bc),
                  matrix(tx$utr3_len / b3, n, b3))                   # nucleotides per bin
  short  <- cbind(matrix(tx$utr5_len < b5, n, b5), matrix(tx$cds_len < bc, n, bc),
                  matrix(tx$utr3_len < b3, n, b3))
  dens <- m / binlen
  dens[short] <- NA                                                  # region shorter than its bins

  cds_total <- rowSums(m[, cds_cols, drop = FALSE])
  used <- cds_total >= min_cds_counts & tx$cds_len >= bc
  rel  <- dens[used, , drop = FALSE] / (cds_total[used] / tx$cds_len[used])

  table <- data.frame(region = rep(c("5UTR", "CDS", "3UTR"), times = bins),
                      bin = unlist(lapply(bins, seq_len)),
                      position = seq_len(sum(bins)),
                      value = colMeans(rel, na.rm = TRUE),
                      n_transcripts = colSums(!is.na(rel)),
                      stringsAsFactors = FALSE)
  list(table = table, n_used = sum(used))
}
