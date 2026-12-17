# Toy tables in the format of region_counts(). The 5' UTR rows have to be ignored.
make_te_data <- function() {
  mk <- function(sample, n_cds, n_utr = 1000) {
    data.frame(sample_name   = sample,
               transcript_id = rep(c("t1", "t2", "t3"), times = 2),
               region        = rep(c("CDS", "5UTR"), each = 3),
               region_length = 100,
               n             = c(n_cds, rep(n_utr, 3)),
               stringsAsFactors = FALSE)
  }
  list(
    rc_ribo = rbind(mk("R1", c(200, 300, 5)),   mk("R2", c(50, 50, 100))),
    rc_rna  = rbind(mk("A1", c(200, 200, 100)), mk("A2", c(100, 100, 100))),
    samples = data.frame(sample_name = c("R1", "R2"), rna_sample = c("A1", "A2"),
                         tissue = c("Kidney", "Liver"), stringsAsFactors = FALSE)
  )
}

test_that("TE is the ratio of the counts per million CDS counts", {
  d   <- make_te_data()
  res <- translation_efficiency(d$rc_ribo, d$rc_rna, d$samples, verbose = FALSE)
  get <- function(s, t, col) res[res$sample_name == s & res$transcript_id == t, col]

  # R1: ribo CDS total 505, A1: RNA CDS total 500
  expect_equal(get("R1", "t1", "te"), (200 / 505) / (200 / 500))
  expect_equal(get("R1", "t2", "te"), (300 / 505) / (200 / 500))
  expect_equal(get("R1", "t1", "log2_te"), log2((200 / 505) / (200 / 500)))
})

test_that("every Ribo sample is compared with its own partner", {
  d   <- make_te_data()
  res <- translation_efficiency(d$rc_ribo, d$rc_rna, d$samples, verbose = FALSE)
  # R2: ribo CDS total 200, partner A2: RNA CDS total 300
  expect_equal(res$te[res$sample_name == "R2" & res$transcript_id == "t1"],
               (50 / 200) / (100 / 300))
  expect_equal(unique(res$rna_sample[res$sample_name == "R2"]), "A2")
})

test_that("transcripts below min_counts get NA, a lower limit gives a value", {
  d <- make_te_data()
  a <- translation_efficiency(d$rc_ribo, d$rc_rna, d$samples, min_counts = 10, verbose = FALSE)
  expect_true(is.na(a$te[a$sample_name == "R1" & a$transcript_id == "t3"]))   # ribo count 5
  b <- translation_efficiency(d$rc_ribo, d$rc_rna, d$samples, min_counts = 1, verbose = FALSE)
  expect_equal(b$te[b$sample_name == "R1" & b$transcript_id == "t3"], (5 / 505) / (100 / 500))
})

test_that("the output has the expected columns and the experiment columns", {
  d   <- make_te_data()
  res <- translation_efficiency(d$rc_ribo, d$rc_rna, d$samples, verbose = FALSE)
  expect_equal(colnames(res), c("sample_name", "rna_sample", "transcript_id", "ribo_n", "rna_n",
                                "ribo_cpm", "rna_cpm", "te", "log2_te", "tissue"))
  expect_equal(unique(res$tissue[res$sample_name == "R2"]), "Liver")
  expect_equal(nrow(res), 6)
})

test_that("missing or wrong pairing gives a clear error", {
  d <- make_te_data()
  expect_error(translation_efficiency(d$rc_ribo, d$rc_rna, d$samples, pair_col = "partner"),
               "needs the columns")
  s2 <- d$samples; s2$rna_sample[2] <- NA
  expect_error(translation_efficiency(d$rc_ribo, d$rc_rna, s2), "no partner")
  s3 <- d$samples; s3$rna_sample[2] <- "A9"
  expect_error(translation_efficiency(d$rc_ribo, d$rc_rna, s3), "not in rc_rna")
})

test_that("the inputs have to come from region_counts()", {
  d <- make_te_data()
  expect_error(translation_efficiency(data.frame(a = 1), d$rc_rna, d$samples), "region_counts")
})

test_that("a summary is printed", {
  d <- make_te_data()
  invisible(capture.output(
    expect_message(translation_efficiency(d$rc_ribo, d$rc_rna, d$samples), "TE for 2 Ribo-seq"),
    type = "message"))
})
