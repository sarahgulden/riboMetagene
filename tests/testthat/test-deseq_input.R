# toy count table: cds is a named list, one count vector (t1, t2, t3) per sample
make_rc <- function(cds) {
  do.call(rbind, lapply(names(cds), function(s) {
    rbind(data.frame(sample_name = s, transcript_id = c("t1", "t2", "t3"), region = "CDS",
                     region_length = 300, n = cds[[s]], stringsAsFactors = FALSE),
          # a UTR row that must NOT be counted
          data.frame(sample_name = s, transcript_id = "t1", region = "5UTR",
                     region_length = 100, n = 99, stringsAsFactors = FALSE))
  }))
}
rc_ribo <- make_rc(list(r1 = c(10, 0, 1), r2 = c(20, 5, 0)))
rc_rna  <- make_rc(list(a1 = c(30, 0, 2), a2 = c(40, 10, 0)))
smp <- data.frame(sample_name = c("r1", "r2"), rna_sample = c("a1", "a2"),
                  tissue = "K", age = c(3, 32), stringsAsFactors = FALSE)

test_that("deseq_input builds the matrix and the sample table", {
  res <- deseq_input(rc_ribo, rc_rna, smp, verbose = FALSE)
  expect_equal(rownames(res$counts), c("t1", "t2"))          # t3 has only 3 counts
  expect_equal(colnames(res$counts), c("r1", "r2", "a1", "a2"))
  expect_true(is.integer(res$counts))
  expect_equal(res$counts["t1", "r1"], 10)                   # UTR row not counted
  expect_equal(res$counts["t1", "a2"], 40)
  expect_equal(res$counts["t2", "r1"], 0)

  expect_equal(rownames(res$coldata), colnames(res$counts))  # same order
  expect_equal(as.character(res$coldata$assay), c("Ribo", "Ribo", "RNA", "RNA"))
  expect_equal(levels(res$coldata$assay)[1], "RNA")          # reference level
  expect_equal(res$coldata$age, c(3, 32, 3, 32))             # RNA rows get the pair's values
  expect_equal(res$coldata$pair, c("r1", "r2", "r1", "r2"))
})

test_that("min_counts = 0 keeps all transcripts", {
  res <- deseq_input(rc_ribo, rc_rna, smp, min_counts = 0, verbose = FALSE)
  expect_equal(nrow(res$counts), 3)
})

test_that("deseq_input gives clear errors", {
  expect_error(deseq_input(rc_ribo, rc_rna, smp[, c("sample_name", "tissue")], verbose = FALSE),
               "rna_sample")
  bad <- smp; bad$sample_name[2] <- "zz"
  expect_error(deseq_input(rc_ribo, rc_rna, bad, verbose = FALSE), "zz")
  bad <- smp; bad$rna_sample[2] <- "yy"
  expect_error(deseq_input(rc_ribo, rc_rna, bad, verbose = FALSE), "yy")
  bad <- smp; bad$rna_sample[2] <- "a1"
  expect_error(deseq_input(rc_ribo, rc_rna, bad, verbose = FALSE), "used twice")
})
