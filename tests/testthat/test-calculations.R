# Transcript t1: 5' UTR 10 nt, CDS 60 nt (tx_pos 11 to 70), 3' UTR 20 nt. The offset is -3, so the
# P-site is tx_pos + 3. t2 has no reads.
tx <- data.frame(transcript_id = c("t1", "t2"), gene_id = c("g1", "g2"), tx_length = 90,
                 utr5_len = 10, cds_len = 60, utr3_len = 20, stringsAsFactors = FALSE)
annot   <- list(exons_tx = NULL, tx_info = tx)
offsets <- data.frame(readlength = c(27, 28), peak_position = c(-3, -3))
mapped  <- list(s1 = data.frame(
  transcript_id = "t1",
  #  P-site in the CDS:  1   4   7   8   9   51  52  | 5' UTR | 3' UTR | outside
  tx_pos     = c(        8,  11, 14, 15, 16, 58, 59,   2,       70,      89),
  readlength = c(        28, 28, 28, 28, 27, 28, 28,   28,      28,      28),
  count      = c(        50, 40, 6,  3,  2,  1,  30,   4,       5,       9)))

test_that("psite_frames counts the frames without the first and last codons", {
  # skip_codons = 2 counts the CDS positions 7 to 51: 7 (frame 0), 8 (frame 1), 9 and 51 (frame 2)
  fr <- psite_frames(mapped, annot, offsets, skip_codons = 2, verbose = FALSE)
  n  <- function(rl) fr$n[fr$readlength == rl][order(fr$frame[fr$readlength == rl])]
  expect_equal(n(28), c(6, 3, 1))
  expect_equal(n(27), c(0, 0, 2))
  expect_equal(fr$fraction[fr$readlength == 28 & fr$frame == 0], 0.6)
})

test_that("region_profile gives the counts at every position of a transcript", {
  pr <- region_profile(mapped, annot, offsets, view = "transcript", transcripts = "t1", verbose = FALSE)
  expect_equal(nrow(pr), 90)
  expect_equal(pr$n[c(5, 11, 14, 17, 18, 19, 61, 62, 73)], c(4, 50, 40, 6, 3, 2, 1, 30, 5))
  expect_equal(sum(pr$n), 141)                                   # all but the 9 outside
  expect_equal(pr$region[c(10, 11, 70, 71)], c("5UTR", "CDS", "CDS", "3UTR"))
  expect_equal(as.character(pr$frame[11:14]), c("0", "1", "2", "0"))
  expect_equal(pr$value[11], 50 / 132 * 1e6)                     # per million P-sites in the CDS
})

test_that("region_profile gives the density per bin relative to the CDS", {
  pr <- region_profile(mapped, annot, offsets, bins = c(1, 2, 1), verbose = FALSE)
  # density: 5' UTR 4 / 10, CDS halves 101 / 30 and 31 / 30, 3' UTR 5 / 20; whole CDS 132 / 60
  expect_equal(pr$value, c(4 / 10, 101 / 30, 31 / 30, 5 / 20) / (132 / 60))
  expect_equal(pr$n_transcripts, rep(1, 4))                      # t2 has no reads
})

test_that("a sample with two equally high peaks votes for the more negative position, in any row order", {
  sig <- data.frame(sample_name = "a", feature = "start", readlength = 28, position = c(-11, -12, -13),
                    signal = c(1, 1, 0.2), raw_count = 1)
  for (d in list(sig, sig[3:1, ])) {
    expect_equal(suppressMessages(find_psite_offsets(d))$peak_position, -12)
    expect_equal(peak_vote_table(d)$position, -12)
  }
})
