# Two samples, b before a; the sample table has them in the other order
counts <- list(b = data.frame(count = c(5, 5), readlength = 27:28),
               a = data.frame(count = c(2, 8), readlength = 27:28))
smp <- data.frame(sample_name = c("a", "b"), filepath = "x", filename = "x",
                  tissue = c("Kidney", "Liver"), months = c(3, 20), stringsAsFactors = FALSE)

test_that("add_sample_columns adds the right values and keeps the row order", {
  res <- readlength_distribution(counts, smp)
  expect_equal(colnames(res), c("sample_name", "readlength", "n", "pct", "tissue", "months"))
  expect_equal(res$sample_name, c("b", "b", "a", "a"))
  expect_equal(res$tissue, c("Liver", "Liver", "Kidney", "Kidney"))
  expect_equal(res$months, c(20, 20, 3, 3))
})

test_that("add_sample_columns works without samples or without experiment columns", {
  base <- readlength_distribution(counts)
  expect_equal(add_sample_columns(base, NULL), base)
  expect_equal(add_sample_columns(base, smp["sample_name"]), base)
})

test_that("extra rows of the sample table are ignored", {
  more <- rbind(smp, data.frame(sample_name = c("c", "c"), filepath = "x", filename = "x",
                                tissue = "Brain", months = 1))
  expect_equal(readlength_distribution(counts, more), readlength_distribution(counts, smp))
})

test_that("problems in the sample table give clear errors", {
  expect_error(readlength_distribution(counts, smp[1, ]), "missing in 'samples': b")
  expect_error(readlength_distribution(counts, smp[c(1, 2, 2), ]), "more than once: b")
  expect_error(readlength_distribution(counts, smp["tissue"]), "sample_name")
  expect_error(readlength_distribution(counts, cbind(smp, n = 1)), "rename these columns.*: n")
})

test_that("the slow functions check the sample table before they start", {
  mapped <- list(a = data.frame(transcript_id = "t1", tx_pos = 30, readlength = 28, count = 5))
  annot  <- list(exons_tx = NULL,
                 tx_info = data.frame(transcript_id = "t1", tx_length = 90, utr5_len = 10,
                                      cds_len = 60, utr3_len = 20))
  off   <- data.frame(readlength = 28, peak_position = -3)
  sites <- data.frame(site_id = "s", transcript_id = "t1", tx_pos = 30, region = "CDS")
  other <- smp[2, ]
  msg   <- "missing in 'samples': a"
  expect_error(psite_frames(mapped, annot, off, samples = other), msg)
  expect_error(region_counts(mapped, annot, off, samples = other), msg)
  expect_error(build_signal_df_tx(mapped, annot, 28, samples = other), msg)
  expect_error(build_signal_df_sites(mapped, sites, annot, 28, samples = other), msg)
  expect_error(build_signal_df_sites(mapped, sites, annot, 28, samples = other, pool_by = "tissue"), msg)
  expect_error(metagene_pipeline(mapped, annot, 28, samples = other), msg)
})
