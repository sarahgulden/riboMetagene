# Calculations that several functions share

# ---- genome -> transcript -------------------------------------------------------------------

# All exons in one GRanges (named by transcript, in 5'->3' order), and for every exon the number
# of nucleotides of its transcript that come before it
exon_offsets <- function(exons_tx) {
  ex <- unlist(exons_tx)
  before <- as.integer(stats::ave(BiocGenerics::width(ex), names(ex),
                                  FUN = function(w) cumsum(w) - w))
  list(ex = ex, before = before)
}

# Genomic positions -> positions on the transcripts (strand-aware). exons: from exon_offsets().
# Returns one row per match: row (of the input), transcript_id, tx_pos. A position outside the
# exons has no row, a position in two transcripts has two
genome_to_tx <- function(chr, pos, strand, exons) {
  ex <- exons$ex
  gr <- GenomicRanges::GRanges(
    seqnames = factor(chr, levels = GenomeInfoDb::seqlevels(ex)),
    ranges   = IRanges::IRanges(start = pos, width = 1),
    strand   = strand
  )
  hits <- IRanges::findOverlaps(gr, ex)
  q <- S4Vectors::queryHits(hits)      # row of the input
  s <- S4Vectors::subjectHits(hits)    # exon

  # position inside the exon, counted from its 5' end (the left end on +, the right end on -)
  on_minus    <- as.character(BiocGenerics::strand(ex))[s] == "-"
  pos_in_exon <- ifelse(on_minus, BiocGenerics::end(ex)[s] - pos[q] + 1L,
                        pos[q] - BiocGenerics::start(ex)[s] + 1L)
  list(row = q, transcript_id = names(ex)[s], tx_pos = exons$before[s] + pos_in_exon)
}

# ---- P-sites and regions --------------------------------------------------------------------

# Regions as numbers (fast): 1 = 5' UTR, 2 = CDS, 3 = 3' UTR. region_names[region] gives the names
region_names <- c("5UTR", "CDS", "3UTR")
region_of <- function(cds_pos, cds_len) 1L + (cds_pos > 0) + (cds_pos > cds_len)

# P-site (psite = TRUE) or 5' end (psite = FALSE) of every row of a mapped table, as plain vectors.
# Rows without an offset or a transcript, and positions outside the transcript, are dropped.
# r = row of the transcript in tx_info, cds_pos: 1 = first nucleotide of the start codon
psite_positions <- function(tab, tx_info, offsets, name, samples, psite = TRUE) {
  r   <- match(tab$transcript_id, tx_info$transcript_id)
  pos <- tab$tx_pos
  if (psite) {
    # the offset is negative (e.g. -12), so subtracting it moves the 5' end 12 nt downstream
    off_s <- offsets_for_sample(offsets, name, samples)
    pos   <- pos - off_s$peak_position[match(tab$readlength, off_s$readlength)]
  }
  keep <- which(pos >= 1 & pos <= tx_info$tx_length[r])        # which() also drops the NAs
  r    <- r[keep]
  pos  <- pos[keep]
  cds_pos <- pos - tx_info$utr5_len[r]
  list(r = r, pos = pos, cds_pos = cds_pos, region = region_of(cds_pos, tx_info$cds_len[r]),
       readlength = tab$readlength[keep], count = tab$count[keep])
}

# TRUE for positions in the CDS without the first and last codons and without the stop codon
# (cds_len runs to the end of the stop codon). v: from psite_positions()
in_counted_cds <- function(v, tx_info, skip_codons) {
  v$cds_pos > 3 * skip_codons & v$cds_pos <= tx_info$cds_len[v$r] - 3 - 3 * skip_codons
}

# ---- offset votes ---------------------------------------------------------------------------

# Counts the votes for every read length (and group). peaks: one row per sample and read length
# with the position of its highest peak. winner = most votes, ties go to the more negative position
count_votes <- function(peaks, offset_by = NULL) {
  grp <- if (is.null(offset_by)) rep("all", nrow(peaks)) else do.call(paste, c(unname(as.list(peaks[offset_by])), sep = " | "))

  votes <- as.data.frame(table(readlength = peaks$readlength, grp = grp, position = peaks$position),
                         stringsAsFactors = FALSE, responseName = "n_samples")
  votes <- votes[votes$n_samples > 0, ]
  votes$readlength <- as.numeric(votes$readlength)
  votes$position   <- as.numeric(votes$position)

  # share of the samples in the same read length and group
  total <- stats::ave(votes$n_samples, votes$readlength, votes$grp, FUN = sum)
  votes$share <- round(100 * votes$n_samples / total, 1)

  votes <- votes[order(votes$readlength, votes$grp, -votes$n_samples, votes$position), ]
  votes$winner <- !duplicated(paste(votes$readlength, votes$grp))

  # bring the group columns back (tissue, library_prep, ...)
  if (!is.null(offset_by)) votes[offset_by] <- peaks[match(votes$grp, grp), offset_by, drop = FALSE]
  rownames(votes) <- NULL
  votes[, c("readlength", offset_by, "position", "n_samples", "share", "winner")]
}
