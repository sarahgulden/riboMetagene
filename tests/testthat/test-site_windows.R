win_tx <- data.frame(transcript_id = c("t1", "t2"),
                     utr5_len = c(10L, 10L), cds_len = c(30L, 30L), utr3_len = c(10L, 10L))

win_annot <- list(tx_info = win_tx)

win_mapped <- list(s1 = data.frame(
  transcript_id = c("t1", "t1", "t1", "t1", "t1", "t2"),
  tx_pos        = c(8L, 9L, 11L, 14L, 16L, 11L),
  readlength    = 27L,
  count         = c(5, 1, 2, 3, 7, 4)
))
# a: window 8..14, b: window 10..16 (overlap), c: window does not fit (ends after 50),
# d: only one position with reads
win_sites <- data.frame(site_id = c("a", "b", "c", "d", "e"),
                        transcript_id = c("t1", "t1", "t1", "t2", "t1"),
                        tx_pos = c(11L, 13L, 49L, 11L, 12L),
                        region = c("CDS", "CDS", "CDS", "CDS", "3UTR"),
                        stringsAsFactors = FALSE)

run_sites <- function(...) {
  out <- NULL
  invisible(utils::capture.output(
    out <- build_signal_df_sites(win_mapped, win_sites, win_annot, readlengths = 27,
                                 upstream = 3, downstream = 3, ...)
  ))
  out
}

test_that("a 5' end that lies in two windows counts in both", {
  res <- run_sites(min_nonzero = 3, feature = "site", set = "m6A")
  expect_equal(res$position, -3:3)
  expect_equal(unique(res$n_sites), 2)              # a and b; c has no window, d has one position
  expect_equal(res$raw_count, c(5, 3, 0, 2, 3, 0, 10))
  expect_equal(unique(res$feature), "site")
  expect_equal(unique(res$set), "m6A")
})

test_that("the summary table says how many sites have a window and how many are kept", {
  out <- utils::capture.output(
    build_signal_df_sites(win_mapped, win_sites, win_annot, readlengths = 27,
                          upstream = 3, downstream = 3, set = "m6A")
  )
  expect_true(any(grepl("3 of 4 sites have a complete window", out)))
  expect_true(any(grepl("of 3, reads at >= 3 positions", out)))
  expect_true(any(grepl("s1 +2", out)))      # sample s1 keeps 2 sites at read length 27

  # verbose = FALSE prints only the first message
  out2 <- utils::capture.output(
    build_signal_df_sites(win_mapped, win_sites, win_annot, readlengths = 27,
                          upstream = 3, downstream = 3, set = "m6A", verbose = FALSE)
  )
  expect_false(any(grepl("sites kept per sample", out2)))
})

test_that("missing columns give an error", {
  expect_error(build_signal_df_sites(win_mapped, win_sites[, c("site_id", "tx_pos")], win_annot,
                                     readlengths = 27), "transcript_id")
})

test_that("regions selects the sites, by default only the CDS", {
  # default: site e (3' UTR) is not used
  expect_output(build_signal_df_sites(win_mapped, win_sites, win_annot, readlengths = 27,
                                      upstream = 3, downstream = 3),
                "4 of 5 sites are in CDS")

  # all regions: e adds its reads (1, 0, 2, 0, 0, 3, 0) and one site
  all_regions <- run_sites(regions = NULL)
  expect_equal(unique(all_regions$n_sites), 3)
  expect_equal(all_regions$raw_count, c(6, 3, 2, 2, 3, 3, 10))

  # only the 3' UTR: just site e
  utr <- run_sites(regions = "3UTR", min_nonzero = 3)
  expect_equal(unique(utr$n_sites), 1)
})

test_that("a missing region column or a wrong region gives an error", {
  expect_error(build_signal_df_sites(win_mapped, win_sites[, c("site_id", "transcript_id", "tx_pos")],
                                     win_annot, readlengths = 27, upstream = 3, downstream = 3),
               "no column 'region'")
  expect_no_error(run_sites(regions = NULL))
  expect_error(run_sites(regions = "exon"), "has to be one or more")
})

test_that("sites in the CDS need a margin, and the sites per transcript are reported", {
  # a: cds_pos 1 (too close to the start), b: cds_pos 3
  m_sites <- data.frame(site_id = c("a", "b"), transcript_id = "t1", tx_pos = c(11L, 13L),
                        region = "CDS", cds_pos = c(1L, 3L), stringsAsFactors = FALSE)
  out <- NULL
  txt <- utils::capture.output(
    out <- build_signal_df_sites(win_mapped, m_sites, win_annot, readlengths = 27,
                                 upstream = 3, downstream = 3, cds_margin = 1)
  )
  expect_true(any(grepl("1 of 2 CDS sites are more than 1 nt away", txt)))
  expect_equal(unique(out$n_sites), 1)                         # only b is kept
  expect_equal(out$raw_count, c(0, 2, 0, 0, 3, 0, 7))

  # no margin: both sites are used
  invisible(utils::capture.output(
    out0 <- build_signal_df_sites(win_mapped, m_sites, win_annot, readlengths = 27,
                                  upstream = 3, downstream = 3, cds_margin = 0)
  ))
  expect_equal(unique(out0$n_sites), 2)
})

test_that("the number of sites and transcripts is reported", {
  txt <- utils::capture.output(
    res <- build_signal_df_sites(win_mapped, win_sites, win_annot, readlengths = 27,
                                 upstream = 3, downstream = 3)
  )
  # a, b (t1) and d (t2) have a complete window
  expect_true(any(grepl("3 sites in 2 transcripts \\(most sites in one transcript: 2\\)", txt)))
  expect_equal(unique(res$n_transcripts), 1)      # the kept sites a and b are both in t1
})

# two samples that have reads at 2 and 1 position of the window of site a: not enough alone, enough together
pool_mapped <- list(
  p1 = data.frame(transcript_id = "t1", tx_pos = c(8L, 9L), readlength = 27L, count = c(1, 1)),
  p2 = data.frame(transcript_id = "t1", tx_pos = 11L,       readlength = 27L, count = 4)
)
pool_sites   <- data.frame(site_id = "a", transcript_id = "t1", tx_pos = 11L, region = "CDS",
                           stringsAsFactors = FALSE)
pool_samples <- data.frame(sample_name = c("p1", "p2"), tissue = "K", stringsAsFactors = FALSE)

test_that("pool_by adds up the samples before the filter", {
  # alone, neither sample has reads at 3 positions
  expect_error(
    utils::capture.output(
      build_signal_df_sites(pool_mapped, pool_sites, win_annot, readlengths = 27,
                            upstream = 3, downstream = 3)),
    "No profile could be built")

  txt <- utils::capture.output(
    pooled <- build_signal_df_sites(pool_mapped, pool_sites, win_annot, readlengths = 27,
                                    upstream = 3, downstream = 3,
                                    pool_by = "tissue", samples = pool_samples)
  )
  expect_equal(unique(pooled$sample_name), "K")
  expect_equal(unique(pooled$n_samples), 2)
  expect_equal(unique(pooled$tissue), "K")
  expect_equal(pooled$raw_count, c(1, 1, 0, 4, 0, 0, 0))
})

test_that("pooling identical samples does not change the normalized profile", {
  same     <- list(s1 = win_mapped$s1, s2 = win_mapped$s1)
  same_smp <- data.frame(sample_name = c("s1", "s2"), tissue = "K", stringsAsFactors = FALSE)
  invisible(utils::capture.output(
    one  <- build_signal_df_sites(win_mapped, win_sites, win_annot, readlengths = 27,
                                  upstream = 3, downstream = 3)))
  invisible(utils::capture.output(
    pool <- build_signal_df_sites(same, win_sites, win_annot, readlengths = 27,
                                  upstream = 3, downstream = 3,
                                  pool_by = "tissue", samples = same_smp)))
  expect_equal(pool$signal, one$signal)
  expect_equal(pool$raw_count, 2 * one$raw_count)
})

test_that("pool_by needs the columns in samples", {
  expect_error(
    build_signal_df_sites(pool_mapped, pool_sites, win_annot, readlengths = 27,
                          upstream = 3, downstream = 3, pool_by = "tissue"),
    "pool_by")
})

test_that("align = codon puts position 0 on the first nucleotide of the codon", {
  # a: first nucleotide of the codon at tx 11-13, b: third nucleotide of the same codon
  codon_sites <- data.frame(site_id = c("a", "b"), transcript_id = "t1",
                            tx_pos = c(11L, 13L), region = "CDS",
                            cds_pos = c(1L, 3L), frame = c(0L, 2L), stringsAsFactors = FALSE)

  # codon alignment: both sites have the window 8..16 (positions -3 to 5), the same as the
  # start codon profile
  invisible(utils::capture.output(
    res <- build_signal_df_sites(win_mapped, codon_sites, win_annot, readlengths = 27,
                                 upstream = 3, downstream = 3, cds_margin = 0, align = "codon")
  ))
  expect_equal(res$position, -3:5)
  expect_equal(unique(res$n_sites), 2)
  expect_equal(res$raw_count, 2 * c(5, 1, 0, 2, 0, 0, 3, 0, 7))   # the reads of tx 8..16, twice

  # site alignment: b is centred on its own nucleotide (window 10..16, positions -3 to 3)
  invisible(utils::capture.output(
    res_site <- build_signal_df_sites(win_mapped, codon_sites[2, ], win_annot, readlengths = 27,
                                      upstream = 3, downstream = 3, cds_margin = 0, align = "site")
  ))
  expect_equal(res_site$position, -3:3)
  expect_equal(res_site$raw_count, c(0, 2, 0, 0, 3, 0, 7))
})

test_that("align = codon needs a frame", {
  no_frame <- data.frame(site_id = "a", transcript_id = "t1", tx_pos = 11L, region = "CDS",
                         stringsAsFactors = FALSE)
  expect_error(
    build_signal_df_sites(win_mapped, no_frame, win_annot, readlengths = 27,
                          upstream = 3, downstream = 3, align = "codon"),
    "frame")
})
