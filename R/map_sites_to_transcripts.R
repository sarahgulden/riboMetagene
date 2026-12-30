#' Map single-nucleotide sites to transcript coordinates
#'
#' Converts genomic sites (for example m6A sites) into positions along the selected transcripts
#' (introns removed, position 1 = first nucleotide of the transcript), with the same arithmetic as
#' map_to_transcripts(). Only sites inside an exon of a selected transcript on the same strand are
#' kept. A site that lies in exons of several selected transcripts gets one row per transcript.
#'
#' @param sites A GRanges, or a data frame with the columns chr, pos and strand ("+" or "-").
#'   By default every site has to be a single nucleotide (see `first_only`). All other columns
#'   (site_id, gene, group, ...) are kept. A site_id is added if there is none.
#' @param annot The list from prepare_annotation() (uses exons_tx and tx_info)
#' @param first_only FALSE (default): sites have to be single nucleotides. TRUE: sites may be
#'   longer (a range, for example a peak); only their first nucleotide on the strand of the site
#'   is used (the left end on "+", the right end on "-"). For a data frame without `pos` this
#'   needs the columns start and end.
#' @return A data frame with site_id, transcript_id, tx_pos and the other columns of `sites`,
#' plus region ("5UTR", "CDS", "3UTR"), cds_pos (1 = first nucleotide of the start codon) and frame (0, 1, 2 inside the CDS, otherwise NA)
#' @export
map_sites_to_transcripts <- function(sites, annot, first_only = FALSE) {

  check_annot(annot, c("exons_tx", "tx_info"))
  exons_tx <- annot$exons_tx
  tx_info  <- annot$tx_info

  # a GRanges becomes a data frame with chr, pos, strand and its metadata columns
  if (inherits(sites, "GRanges")) {
    longer <- BiocGenerics::width(sites) != 1
    if (any(longer)) {
      if (!first_only) {
        stop("'sites' has to be single nucleotides (width 1). To use only the first nucleotide ",
             "of longer ranges, set first_only = TRUE", call. = FALSE)
      }
      say(sum(longer), " of ", length(sites), " sites are longer than 1 nt: only their first ",
          "nucleotide is used\n", sep = "")
      # resize(fix = "start") keeps the 5' end of the range on ITS strand (right end on "-")
      sites <- IRanges::resize(sites, width = 1, fix = "start")
    }
    sites <- data.frame(chr    = as.character(GenomeInfoDb::seqnames(sites)),
                        pos    = BiocGenerics::start(sites),
                        strand = as.character(BiocGenerics::strand(sites)),
                        as.data.frame(S4Vectors::mcols(sites)),
                        stringsAsFactors = FALSE)
  }

  # a data frame with start and end instead of pos: take the first nucleotide on the strand
  if (first_only && !"pos" %in% colnames(sites) &&
      all(c("start", "end", "strand") %in% colnames(sites))) {
    longer <- sites$start != sites$end
    if (any(longer)) {
      say(sum(longer), " of ", nrow(sites), " sites are longer than 1 nt: only their first ",
          "nucleotide is used\n", sep = "")
    }
    sites$pos <- ifelse(sites$strand == "-", sites$end, sites$start)
  }

  absent <- setdiff(c("chr", "pos", "strand"), colnames(sites))
  if (length(absent) > 0) {
    stop("'sites' needs the columns chr (chromosome, e.g. \"chr1\"), pos (1-based position) and ",
         "strand (\"+\" or \"-\"). Missing: ", paste(absent, collapse = ", "),
         ". Found: ", paste(colnames(sites), collapse = ", "),
         ". Rename your columns, for example colnames(sites)[colnames(sites) == \"position\"] <- \"pos\". ",
         "All other columns (gene, group, ...) are kept.", call. = FALSE)
  }
  if (!all(sites$strand %in% c("+", "-"))) stop("The strand of every site has to be + or -", call. = FALSE)
  if (!"site_id" %in% colnames(sites)) sites$site_id <- paste0("site_", seq_len(nrow(sites)))
  if (anyDuplicated(sites$site_id)) stop("site_id has to be unique", call. = FALSE)

  # 1. all exons in one GRanges (named by transcript, in 5'->3' order) and the number of
  #    transcript nucleotides before each exon
  ex <- unlist(exons_tx)
  tx_offset <- as.integer(stats::ave(BiocGenerics::width(ex), names(ex),
                                     FUN = function(w) cumsum(w) - w))

  # 2. keep sites on sequences that the annotation knows
  total <- nrow(sites)
  known <- sites$chr %in% GenomeInfoDb::seqlevels(ex)
  if (!any(known)) {
    stop("None of the chromosome names in 'sites' are in the annotation. ",
         "Do both use the same naming (e.g. 'chr1' vs '1')?", call. = FALSE)
  }
  say("Skipping", sum(!known), "sites on sequences that are not in the annotation\n")
  sites <- sites[known, , drop = FALSE]

  # 3. which exon contains each site? (strand-aware)
  gr <- GenomicRanges::GRanges(
    seqnames = factor(sites$chr, levels = GenomeInfoDb::seqlevels(ex)),
    ranges   = IRanges::IRanges(start = sites$pos, width = 1),
    strand   = sites$strand
  )
  hits <- IRanges::findOverlaps(gr, ex)
  q <- S4Vectors::queryHits(hits)      # row of `sites`
  s <- S4Vectors::subjectHits(hits)    # exon

  # position inside the exon, counted from its 5' end (left on +, right on -)
  on_minus    <- as.character(BiocGenerics::strand(ex))[s] == "-"
  pos_in_exon <- ifelse(on_minus,
                        BiocGenerics::end(ex)[s] - sites$pos[q] + 1L,
                        sites$pos[q] - BiocGenerics::start(ex)[s] + 1L)

  out <- sites[q, , drop = FALSE]
  out$transcript_id <- names(ex)[s]
  out$tx_pos        <- tx_offset[s] + pos_in_exon


  # 4. region, position in the CDS and frame
  i <- match(out$transcript_id, tx_info$transcript_id)
  out$cds_pos <- out$tx_pos - tx_info$utr5_len[i]       # 1 = first nucleotide of the start codon
  out$region  <- ifelse(out$cds_pos < 1, "5UTR",
                        ifelse(out$cds_pos <= tx_info$cds_len[i], "CDS", "3UTR"))
  out$frame   <- ifelse(out$region == "CDS", (out$cds_pos - 1) %% 3, NA_integer_)

  front <- c("site_id", "transcript_id", "tx_pos")
  out   <- out[, c(front, setdiff(colnames(out), front)), drop = FALSE]
  rownames(out) <- NULL

  # 5. report where the sites went (a site in two transcripts is counted once)
  n_mapped <- length(unique(q))
  n_multi  <- length(unique(q[duplicated(q)]))
  say("Mapped ", n_mapped, " of ", total, " sites to the selected transcripts\n", sep = "")
  say("  ", nrow(sites) - n_mapped, " sites on known sequences lie outside the exons of the ",
      "selected transcripts (introns, intergenic, other isoforms or genes, other strand)\n", sep = "")
  if (n_multi > 0) {
    say("  ", n_multi, " sites lie in more than one selected transcript and get one row for each\n", sep = "")
  }
  say("  Regions of the mapped sites:",
      paste(names(table(out$region)), table(out$region), collapse = ", "), "\n")
  out
}
