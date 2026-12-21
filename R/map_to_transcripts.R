#' Map 5' end count tables to transcript coordinates
#'
#' Converts the genomic 5' end positions from extract_5prime() into positions along the
#' selected transcripts (introns removed, position 1 = first nucleotide of the transcript).
#' Only 5' ends inside an exon of a selected transcript, on the same strand, are kept.
#'
#' How it works: every exon gets a number = how many transcript nucleotides come before it.
#' A 5' end inside an exon then converts to a transcript position by simple arithmetic.
#'
#' @param counts One count table (from bam_to_5prime_counts()) or a named list of them
#'   (from extract_5prime() or read_5prime_tables())
#' @param annot The list from prepare_annotation() (uses its element exons_tx)
#' @param strand "same" (default): the read is on the strand of its transcript, as in the
#'   Ribo-seq data. "reverse": the read is on the opposite strand, as in reverse-stranded
#'   RNA-seq libraries (most dUTP kits); the strand of the 5' ends is flipped before mapping.
#'   Check it on one sample: with the wrong setting almost no reads map.
#' @param verbose Show a progress bar over the samples and a table with the mapping report
#'   at the end. Default TRUE
#' @return Same structure as `counts`: each table has the columns
#'   transcript_id, tx_pos, readlength, count (number of reads whose 5' end is there).
#'   The mapping report (one row per sample) is stored as attr(result, "mapping_report").
#' @export
map_to_transcripts <- function(counts, annot, strand = c("same", "reverse"), verbose = TRUE) {

  strand <- match.arg(strand)
  check_annot(annot, "exons_tx")

  # 1. one GRanges with all exons (named by transcript ID, in 5'->3' order within a transcript)
  ex <- unlist(annot$exons_tx)

  # 2. for every exon: nucleotides of its transcript that come before it
  #    (cumulative exon width within the transcript, minus the exon's own width)
  tx_offset <- as.integer(stats::ave(BiocGenerics::width(ex), names(ex),
                              FUN = function(w) cumsum(w) - w))

  # a single table is handled like a list with one sample, and returned as a table
  single <- is.data.frame(counts)
  if (single) counts <- list(counts = counts)
  if (is.null(names(counts)) || any(names(counts) == "")) {
    stop("A list of count tables has to be named (the names are the sample names).", call. = FALSE)
  }

  # 3. map the samples one after the other
  n_samples <- length(counts)
  pb <- if (verbose && n_samples > 1) utils::txtProgressBar(min = 0, max = n_samples, style = 3) else NULL
  result <- list()
  report <- list()
  for (i in seq_len(n_samples)) {
    name <- names(counts)[i]
    one  <- map_one_sample(counts[[i]], ex, tx_offset, strand, name)
    result[[name]] <- one$table
    report[[name]] <- one$report
    if (!is.null(pb)) utils::setTxtProgressBar(pb, i)
    invisible(gc())   # free memory before the next sample
  }
  if (!is.null(pb)) close(pb)

  # 4. mapping report: one row per sample
  report <- do.call(rbind, unname(report))
  rownames(report) <- names(counts)
  if (verbose) print_mapping_report(report, strand)

  if (single) {
    out <- result[[1]]
    attr(out, "mapping_report") <- report
    return(out)
  }
  attr(result, "mapping_report") <- report
  result
}

# internal: map the 5' end table of one sample; returns the mapped table and a one-row report
map_one_sample <- function(tab, ex, tx_offset, strand, name) {

  total <- sum(tab$count)

  # keep only 5' ends on chromosomes/scaffolds that the annotation knows
  known <- tab$chr %in% GenomeInfoDb::seqlevels(ex)
  if (!any(known)) {
    stop("None of the chromosome names in the count table are in the annotation (sample: ", name, "). ",
         "Do both use the same naming (e.g. 'chr1' vs '1')?", call. = FALSE)
  }
  n_unknown <- sum(tab$count[!known])
  tab <- tab[known, ]

  # reverse-stranded library: the read lies on the opposite strand of its transcript
  st <- tab$strand
  if (strand == "reverse") st <- ifelse(st == "+", "-", ifelse(st == "-", "+", st))

  # one 1 nt range per row, with exactly the same chromosome list as the exons
  gr <- GenomicRanges::GRanges(
    seqnames = factor(tab$chr, levels = GenomeInfoDb::seqlevels(ex)),
    ranges   = IRanges::IRanges(start = tab$pos, width = 1),
    strand   = st
  )

  # which exon contains each 5' end? (strand-aware: only exons on the same strand match)
  hits <- IRanges::findOverlaps(gr, ex)
  q <- S4Vectors::queryHits(hits)      # row of the count table
  s <- S4Vectors::subjectHits(hits)    # exon

  # position inside the exon, counted from the exon's 5' end:
  # the left end on the + strand, the right end on the - strand
  on_minus    <- as.character(BiocGenerics::strand(ex))[s] == "-"
  pos_in_exon <- ifelse(on_minus,
                        BiocGenerics::end(ex)[s] - tab$pos[q] + 1L,
                        tab$pos[q] - BiocGenerics::start(ex)[s] + 1L)

  out <- data.frame(
    transcript_id = names(ex)[s],
    tx_pos        = tx_offset[s] + pos_in_exon,
    readlength    = tab$readlength[q],
    count         = tab$count[q],
    stringsAsFactors = FALSE
  )

  # Where did the reads go? A 5' end that lies in exons of two selected transcripts
  # (overlapping genes on the same strand) gives two rows, so count every 5' end only once
  # in the "mapped" number.
  n_mapped  <- sum(tab$count[unique(q)])
  n_multi   <- sum(tab$count[unique(q[duplicated(q)])])
  n_outside <- sum(tab$count) - n_mapped

  report <- data.frame(
    reads             = total,
    mapped            = n_mapped,
    mapped_pct        = 100 * n_mapped / total,
    not_in_annotation = n_unknown,
    outside_exons     = n_outside,
    in_several        = n_multi
  )
  list(table = out, report = report)
}

# internal: print the explanation and the table (sample names shortened for the display)
print_mapping_report <- function(report, strand) {
  say("\nMapping report. reads: all reads of the sample. mapped: reads whose 5' end lies in an",
      "exon of a selected transcript (counted once). not_in_annotation: reads on sequences",
      "that are not in the annotation (for example scaffolds). outside_exons: reads on known",
      "sequences that are not in an exon of a selected transcript (introns, intergenic,",
      "other isoforms or genes, other strand). in_several: mapped reads that lie in exons of",
      "more than one selected transcript and are counted for each of them.\n")
  shown <- report
  shown$mapped_pct <- round(shown$mapped_pct, 1)
  rownames(shown)  <- shorten_names(rownames(report))
  if (strand == "reverse") say("The strand of the 5' ends was reversed (reverse-stranded library).\n")
  say_table(shown)
  invisible(report)
}

# internal: remove the part that all names have in common at the end
# (for example "_trim_v2_no_rrna_Aligned.sortedByCoord.out"), cut at a "_" or "."
shorten_names <- function(x) {
  if (length(x) < 2) return(x)
  rev_chars <- lapply(strsplit(x, ""), rev)
  n_min <- min(lengths(rev_chars))
  k <- 0
  while (k < n_min && length(unique(vapply(rev_chars, function(ch) ch[k + 1], ""))) == 1) k <- k + 1
  if (k == 0) return(x)
  suffix <- substring(x[1], nchar(x[1]) - k + 1)
  p <- regexpr("[_.]", suffix)               # first "_" or "." in the common end
  if (p < 0) return(x)
  short <- substr(x, 1, nchar(x) - (k - p + 1))
  if (any(short == "") || anyDuplicated(short)) return(x)
  short
}
