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

map_quiet <- function(counts, annot, ...) {
  map_to_transcripts(counts, annot, verbose = FALSE, ...)
}
strip_report <- function(x) { attr(x, "mapping_report") <- NULL; x }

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

test_that("the mapping report has the numbers of the toy data", {
  rep <- attr(map_quiet(toy_counts, map_annot), "mapping_report")
  expect_equal(colnames(rep), c("reads", "mapped", "mapped_pct", "not_in_annotation",
                                "outside_exons", "in_several"))
  expect_equal(rep$reads, 22)               # all reads
  expect_equal(rep$not_in_annotation, 7)    # chrUn
  expect_equal(rep$mapped, 11)              # 3 + 1 + 2 + 5
  expect_equal(rep$outside_exons, 4)        # the '-' read at 520
  expect_equal(rep$in_several, 0)
  expect_equal(rep$mapped_pct, 100 * 11 / 22)
})

test_that("verbose prints the table, and verbose = FALSE prints nothing", {
  expect_output(map_to_transcripts(toy_counts, map_annot), "Mapping report")
  expect_output(map_to_transcripts(toy_counts, map_annot), "mapped_pct")
  expect_silent(map_to_transcripts(toy_counts, map_annot, verbose = FALSE))
})

test_that("a named list gives a named list and one report row per sample", {
  res <- map_quiet(list(a = toy_counts, b = toy_counts), map_annot)
  expect_equal(names(res), c("a", "b"))
  expect_equal(rownames(attr(res, "mapping_report")), c("a", "b"))
})

test_that("an unnamed list is rejected", {
  expect_error(map_quiet(list(toy_counts, toy_counts), map_annot), "has to be named")
})

test_that("strand = 'reverse' maps reverse-stranded reads like normal reads", {
  flipped <- toy_counts
  flipped$strand <- ifelse(flipped$strand == "+", "-", "+")
  res_reverse <- map_quiet(flipped, map_annot, strand = "reverse")
  res_same    <- map_quiet(toy_counts, map_annot)
  expect_equal(strip_report(res_reverse), strip_report(res_same))
  # with the wrong setting almost nothing maps: only the '-' read at 520 becomes '+' and hits t_plus
  wrong <- attr(map_quiet(flipped, map_annot), "mapping_report")
  expect_equal(wrong$mapped, 4)
})

test_that("an unknown strand setting is rejected", {
  expect_error(map_quiet(toy_counts, map_annot, strand = "both"))
})

test_that("no known chromosome gives an error", {
  bad <- toy_counts
  bad$chr <- "chrX"
  expect_error(map_quiet(bad, map_annot), "None of the chromosome names")
})

test_that("the annotation has to be the whole list", {
  expect_error(map_quiet(toy_counts, toy_exons), "prepare_annotation")
})

test_that("sample names are shortened at a '_' or '.' boundary", {
  expect_equal(shorten_names(c("S1_Ribo_KI_20_x_Aligned.out", "S2_Ribo_LIV_3_x_Aligned.out")),
               c("S1_Ribo_KI_20", "S2_Ribo_LIV_3"))
  # "20" and "120" share the end "20_x": only "_x" may be removed, not part of a number
  expect_equal(shorten_names(c("A_KI_20_x", "B_LIV_120_x")), c("A_KI_20", "B_LIV_120"))
  expect_equal(shorten_names("only_one_name"), "only_one_name")
})
