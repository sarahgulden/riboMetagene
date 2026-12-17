# Toy transcript t1: 5' UTR 10 nt, CDS 60 nt, 3' UTR 20 nt (tx_length 90). t2 has no reads.
# With offset -3 the P-site is tx_pos + 3. With skip_codons = 2 the CDS counts cds_pos 7 to 51 (45 nt).
make_rc_data <- function() {
  tx_info <- data.frame(
    transcript_id = c("t1", "t2"), gene_id = c("g1", "g2"),
    tx_length = c(90, 90), utr5_len = c(10, 10), cds_len = c(60, 60), utr3_len = c(20, 20),
    stringsAsFactors = FALSE)
  mapped <- list(s1 = data.frame(
    transcript_id = c("t1", "t1", "t1", "t1", "t1", "t1", "t1", "t1", "tX"),
    tx_pos        = c(2,    6,    10,   30,   40,   70,   89,   30,   30),
    readlength    = c(28,   28,   28,   28,   28,   28,   28,   30,   28),
    count         = c(4,    1,    7,    10,   5,    2,    9,    100,  50),
    stringsAsFactors = FALSE))
  list(annot = list(exons_tx = NULL, tx_info = tx_info),
       mapped = mapped,
       offsets = data.frame(readlength = 28, peak_position = -3))
}

test_that("region_counts counts the P-sites per region", {
  d   <- make_rc_data()
  res <- region_counts(d$mapped, d$annot, d$offsets, skip_codons = 2, verbose = FALSE)
  t1  <- res[res$transcript_id == "t1", ]
  get <- function(df, reg, col) df[df$region == reg, col]

  # tx_pos 2 and 6 -> 5' UTR (4 + 1); tx_pos 10 is in the skipped first codons;
  # tx_pos 30 and 40 -> CDS (10 + 5); tx_pos 70 -> 3' UTR; tx_pos 89 lies beyond the transcript;
  # read length 30 has no offset and transcript tX is not in tx_info
  expect_equal(get(t1, "5UTR", "n"), 5)
  expect_equal(get(t1, "CDS", "n"),  15)
  expect_equal(get(t1, "3UTR", "n"), 2)
  # lengths that were counted
  expect_equal(get(t1, "5UTR", "region_length"), 10)
  expect_equal(get(t1, "CDS", "region_length"),  45)
  expect_equal(get(t1, "3UTR", "region_length"), 20)
})

test_that("psite = FALSE counts the 5' ends without offsets and with all read lengths", {
  d   <- make_rc_data()
  res <- region_counts(d$mapped, d$annot, psite = FALSE, skip_codons = 2, verbose = FALSE)
  t1  <- res[res$transcript_id == "t1", ]
  get <- function(df, reg, col) df[df$region == reg, col]

  # no shift: tx_pos 2, 6 and 10 -> 5' UTR (4 + 1 + 7); tx_pos 30 and 40 -> CDS (10 + 5)
  # plus read length 30 at tx_pos 30 (+ 100); tx_pos 70 lies in the skipped last codons;
  # tx_pos 89 -> 3' UTR (9); tX is not in tx_info
  expect_equal(get(t1, "5UTR", "n"), 12)
  expect_equal(get(t1, "CDS", "n"),  115)
  expect_equal(get(t1, "3UTR", "n"), 9)
})

test_that("psite = TRUE without offsets stops, psite = FALSE with offsets warns", {
  d <- make_rc_data()
  expect_error(region_counts(d$mapped, d$annot, verbose = FALSE), "offsets")
  expect_warning(region_counts(d$mapped, d$annot, d$offsets, psite = FALSE, verbose = FALSE),
                 "ignored")
})

test_that("region_counts has a row of zeros for transcripts without reads", {
  d   <- make_rc_data()
  res <- region_counts(d$mapped, d$annot, d$offsets, skip_codons = 2, verbose = FALSE)
  expect_equal(nrow(res), 6)                       # 2 transcripts x 3 regions
  expect_true(all(res$n[res$transcript_id == "t2"] == 0))
})

test_that("region_counts adds the sample columns and keeps the order", {
  d   <- make_rc_data()
  smp <- data.frame(sample_name = "s1", tissue = "Kidney", stringsAsFactors = FALSE)
  res <- region_counts(d$mapped, d$annot, d$offsets, skip_codons = 2, samples = smp, verbose = FALSE)
  expect_true("tissue" %in% colnames(res))
  expect_equal(unique(res$tissue), "Kidney")
  expect_equal(res$transcript_id[1:2], c("t1", "t2"))
})

test_that("region_counts reports the share per region", {
  d <- make_rc_data()
  invisible(capture.output(
    expect_message(region_counts(d$mapped, d$annot, d$offsets, skip_codons = 2), "P-sites per region"),
    type = "message"))
  invisible(capture.output(
    expect_message(region_counts(d$mapped, d$annot, psite = FALSE, skip_codons = 2), "5' ends per region"),
    type = "message"))
})

test_that("region_counts rejects a data frame as mapped", {
  d <- make_rc_data()
  expect_error(region_counts(d$mapped[[1]], d$annot, d$offsets), "named list")
})
