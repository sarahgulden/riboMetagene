# Toy annotation, 5' -> 3' order within each transcript:
#  t_plus : + strand, exons 100-199 and 500-549 (100 nt before the second exon)
#  t_minus: - strand, exons 900-999 and 300-349 (its 5' end is position 999)
toy_exons <- GenomicRanges::GRangesList(
  t_plus  = GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100, 500), c(199, 549)), strand = "+"),
  t_minus = GenomicRanges::GRanges("chr1", IRanges::IRanges(c(900, 300), c(999, 349)), strand = "-")
)
map_annot <- list(exons_tx = toy_exons)       # the function wants the annotation list

toy_counts <- data.frame(
  chr = c("chr1", "chr1", "chr1", "chr1", "chr1", "chrUn"),
  pos = c(520, 100, 980, 320, 520, 50),
  strand = c("+", "+", "-", "-", "-", "+"),
  readlength = 28L,
  count = c(3, 1, 2, 5, 4, 7),
  stringsAsFactors = FALSE
)

map_quiet <- function(counts, annot) {
  out <- NULL
  invisible(utils::capture.output(out <- map_to_transcripts(counts, annot)))
  out
}

test_that("positions are converted correctly on both strands, across an intron", {
  res <- map_quiet(toy_counts, map_annot)
  key <- paste(res$transcript_id, res$tx_pos, res$count)
  expect_setequal(key, c("t_plus 1 1",      # first nucleotide of the transcript
                         "t_plus 121 3",    # 100 nt of exon 1 + position 21 in exon 2
                         "t_minus 20 2",    # 999 is position 1, so 980 is position 20
                         "t_minus 130 5"))  # 100 nt of exon 1 + position 30 in exon 2
})

test_that("a 5' end on the wrong strand is not mapped", {
  res <- map_quiet(toy_counts, map_annot)
  expect_false(any(res$count == 4))          # the '-' read at position 520
})

test_that("the output has the expected columns", {
  res <- map_quiet(toy_counts, map_annot)
  expect_equal(colnames(res), c("transcript_id", "tx_pos", "readlength", "count"))
})

test_that("reads on unknown sequences are skipped and reported", {
  expect_output(map_to_transcripts(toy_counts, map_annot), "Skipping 7 reads")
  expect_output(map_to_transcripts(toy_counts, map_annot), "Mapped 11 of 22 reads")
})

test_that("a named list gives a named list", {
  res <- map_quiet(list(a = toy_counts, b = toy_counts), map_annot)
  expect_equal(names(res), c("a", "b"))
})

test_that("no known chromosome gives an error", {
  bad <- toy_counts
  bad$chr <- "chrX"
  expect_error(map_quiet(bad, map_annot), "None of the chromosome names")
})

test_that("the annotation has to be the whole list", {
  expect_error(map_quiet(toy_counts, toy_exons), "prepare_annotation")
})
