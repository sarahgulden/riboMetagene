# Toy mapped tables: sample a has 100 reads (t1: 60, t2: 30, t3: 10), sample b 100 reads (t2: 70, t1: 30)
toy_dom <- list(
  a = data.frame(transcript_id = c("t1", "t1", "t2", "t3"), tx_pos = c(1L, 2L, 5L, 9L),
                 readlength = c(27L, 27L, 27L, 30L), count = c(40, 20, 30, 10)),
  b = data.frame(transcript_id = c("t2", "t1"), tx_pos = c(3L, 4L),
                 readlength = 27L, count = c(70, 30))
)

dom_quiet <- function(...) {
  out <- NULL
  invisible(utils::capture.output(out <- transcript_dominance(...)))
  out
}

test_that("shares are calculated per sample and add up reads over rows of a transcript", {
  res <- dom_quiet(toy_dom, n = 2)
  expect_equal(res$sample_name, c("a", "b"))
  expect_equal(res$top1_transcript, c("t1", "t2"))
  expect_equal(res$top1_share, c(60, 70))
  expect_equal(res$top_n_share, c(90, 100))
  expect_equal(res$mapped_reads, c(100, 100))
})

test_that("readlengths restricts the reads that are counted", {
  res <- dom_quiet(toy_dom, n = 1, readlengths = 27)
  expect_equal(res$mapped_reads[res$sample_name == "a"], 90)       # the 10 reads of 30 nt are left out
  expect_equal(res$top1_share[res$sample_name == "a"], round(100 * 60 / 90, 1))
})

test_that("gene and experiment columns are added when given", {
  tx_info <- data.frame(transcript_id = c("t1", "t2", "t3"), gene_id = c("g1", "g2", "g3"))
  dom_annot <- list(tx_info = tx_info)           # the function wants the annotation list
  samples <- data.frame(sample_name = c("a", "b"), tissue = c("Kidney", "Liver"))
  res <- dom_quiet(toy_dom, annot = dom_annot, samples = samples)
  expect_equal(res$top1_gene, c("g1", "g2"))
  expect_equal(res$tissue, c("Kidney", "Liver"))
})

test_that("a single table instead of a list gives an error", {
  expect_error(transcript_dominance(toy_dom$a), "named list")
})

test_that("the annotation has to be the whole list", {
  tx_info <- data.frame(transcript_id = "t1", gene_id = "g1")
  expect_error(dom_quiet(toy_dom, annot = tx_info), "prepare_annotation")
})
