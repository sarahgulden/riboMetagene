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

  # 1. all exons, and the number of transcript nucleotides before each exon
  exons <- exon_offsets(annot$exons_tx)

  # a single table is handled like a list with one sample, and returned as a table
  single <- is.data.frame(counts)
  if (single) counts <- list(counts = counts)
  if (is.null(names(counts)) || any(names(counts) == "")) {
    stop("A list of count tables has to be named (the names are the sample names).", call. = FALSE)
  }

  # 2. map the samples one after the other
  n_samples <- length(counts)
  pb <- if (verbose && n_samples > 1) utils::txtProgressBar(min = 0, max = n_samples, style = 3) else NULL
  result <- list()
  report <- list()
  for (i in seq_len(n_samples)) {
    name <- names(counts)[i]
    one  <- map_one_sample(counts[[i]], exons, strand, name)
    result[[name]] <- one$table
    report[[name]] <- one$report
    if (!is.null(pb)) utils::setTxtProgressBar(pb, i)
    invisible(gc())   # free memory before the next sample
  }
  if (!is.null(pb)) close(pb)

  # 3. mapping report: one row per sample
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
map_one_sample <- function(tab, exons, strand, name) {

  total <- sum(tab$count)

  # keep only 5' ends on chromosomes/scaffolds that the annotation knows
  known <- tab$chr %in% GenomeInfoDb::seqlevels(exons$ex)
  if (!any(known)) {
    stop("None of the chromosome names in the count table are in the annotation (sample: ", name, "). ",
         "Do both use the same naming (e.g. 'chr1' vs '1')?", call. = FALSE)
  }
  n_unknown <- sum(tab$count[!known])
  tab <- tab[known, ]

  # reverse-stranded library: the read lies on the opposite strand of its transcript
  st <- tab$strand
  if (strand == "reverse") st <- ifelse(st == "+", "-", ifelse(st == "-", "+", st))

  # position of every 5' end on the transcripts (only exons on the same strand match)
  hit <- genome_to_tx(tab$chr, tab$pos, st, exons)
  q   <- hit$row                       # row of the count table

  out <- data.frame(
    transcript_id = hit$transcript_id,
    tx_pos        = hit$tx_pos,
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

