# Toy data: window of 3 nt upstream, 3 nt codon, 3 nt downstream (9 positions)
toy_tx <- data.frame(
  transcript_id = c("t1", "t2"), gene_id = c("g1", "g2"),
  tx_length = c(50L, 50L), utr5_len = c(10L, 10L), cds_len = c(30L, 30L), utr3_len = c(10L, 10L)
)
# start codon at tx_pos 11, so the window covers tx_pos 8..16 (positions -3..5)
toy_mapped <- list(s1 = data.frame(
  transcript_id = c("t1", "t1", "t1", "t2"),
  tx_pos        = c(8L, 9L, 11L, 11L),
  readlength    = 27L,
  count         = c(5, 1, 2, 4)
))

toy_annot <- list(tx_info = toy_tx)


run_signal <- function(...) {
  out <- NULL
  invisible(utils::capture.output(
    out <- build_signal_df_tx(toy_mapped, toy_annot, readlengths = 27, features = "start",
                              upstream = 3, downstream = 3, ...)
  ))
  out
}

test_that("min_nonzero keeps only sites with enough non-zero positions", {
  res <- run_signal(min_nonzero = 3)      # t1 has 3 positions with reads, t2 only 1
  expect_equal(unique(res$n_sites), 1)
  expect_equal(res$raw_count[res$position == -3], 5)
  expect_equal(res$raw_count[res$position == 0], 2)   # the 4 reads of t2 are not counted
})

test_that("a lower min_nonzero keeps more sites", {
  res <- run_signal(min_nonzero = 1)
  expect_equal(unique(res$n_sites), 2)
  expect_equal(res$raw_count[res$position == 0], 6)
})

test_that("profile has one row per position and the expected columns", {
  res <- run_signal(min_nonzero = 1)
  expect_equal(nrow(res), 9)
  expect_equal(res$position, -3:5)
  expect_true(all(c("sample_name", "feature", "readlength", "position", "signal",
                    "n_sites", "raw_count") %in% colnames(res)))
})

test_that("min_nonzero does not depend on the window length", {
  # same sites, longer window: the same transcript is kept
  out <- NULL
  invisible(utils::capture.output(
    out <- build_signal_df_tx(toy_mapped, toy_annot, readlengths = 27, features = "start",
                              upstream = 8, downstream = 20, min_nonzero = 3)
  ))
  expect_equal(unique(out$n_sites), 1)
})

test_that("top_upstream_peaks returns peaks, fractions and the tie rule", {
  sig <- data.frame(sample_name = "s1", feature = "start", readlength = 27L,
                    position = -3:2, raw_count = c(3, 5, 3, 0, 9, 2), signal = 0)
  pk <- top_upstream_peaks(sig, n = 3, value = "raw_count")
  expect_equal(pk$position, c(-2, -3, -1))          # tie between -3 and -1: -3 first
  expect_equal(pk$rank, 1:3)
  expect_equal(pk$fraction[1], 5 / 11)              # only positions before 0 count
  expect_equal(pk$fraction, c(5, 3, 3) / 11)
})

test_that("top_upstream_peaks works per sample and read length", {
  sig <- rbind(
    data.frame(sample_name = "s1", feature = "start", readlength = 27L, position = -2:-1, raw_count = c(1, 4), signal = 0),
    data.frame(sample_name = "s2", feature = "start", readlength = 27L, position = -2:-1, raw_count = c(6, 2), signal = 0)
  )
  pk <- top_upstream_peaks(sig, n = 1, value = "raw_count")
  expect_equal(pk$position[pk$sample_name == "s1"], -1)
  expect_equal(pk$position[pk$sample_name == "s2"], -2)
})

test_that("top_upstream_peaks complains about a missing column", {
  sig <- data.frame(sample_name = "s1", feature = "start", readlength = 27L, position = -1, signal = 1)
  expect_error(top_upstream_peaks(sig, value = "raw_count"), "raw_count")
})

test_that("the summary table says how many sites were kept out of all sites with a window", {
  expect_output(
    build_signal_df_tx(toy_mapped, toy_annot, readlengths = 27, features = "start",
                       upstream = 3, downstream = 3, min_nonzero = 3),
    "complete window: start 2"
  )
  # one site of two is kept in sample s1 at read length 27
  expect_output(
    build_signal_df_tx(toy_mapped, toy_annot, readlengths = 27, features = "start",
                       upstream = 3, downstream = 3, min_nonzero = 3),
    "s1 +1"
  )
})

test_that("the message says how many transcripts there were in total", {
  expect_output(
    build_signal_df_tx(toy_mapped, toy_annot, readlengths = 27, features = "start",
                       upstream = 3, downstream = 3, min_nonzero = 3),
    "start codon: 2 of 2 transcripts have a complete window"
  )
  # a window of 30 nt after the stop codon does not fit into the 10 nt 3' UTR: no transcript
  # has a complete window, so the message comes first and then the function stops
  out <- utils::capture.output(
    try(build_signal_df_tx(toy_mapped, toy_annot, readlengths = 27, features = "stop",
                           upstream = 3, downstream = 30, min_nonzero = 1), silent = TRUE)
  )
  expect_true(any(grepl("stop codon: 0 of 2 transcripts", out)))
  expect_error(
    utils::capture.output(
      build_signal_df_tx(toy_mapped, toy_annot, readlengths = 27, features = "stop",
                         upstream = 3, downstream = 30, min_nonzero = 1)
    ),
    "No profile could be built"
  )
})

test_that("top_upstream_peaks uses the normalized signal by default", {
  sig <- data.frame(sample_name = "s1", feature = "start", readlength = 27L,
                    position = -3:-1, raw_count = c(0, 1, 50), signal = c(0, 1, 0.2))
  expect_equal(top_upstream_peaks(sig, n = 1)$position, -2)                         # signal
  expect_equal(top_upstream_peaks(sig, n = 1, value = "raw_count")$position, -1)    # raw reads
})

test_that("start and stop codon can have different windows", {
  # reads around the start codon (tx_pos 8, 9, 11) and the stop codon (33, 35, 38)
  mapped2 <- list(s1 = data.frame(transcript_id = "t1",
                                  tx_pos = c(8L, 9L, 11L, 33L, 35L, 38L),
                                  readlength = 27L, count = 1))
  out <- NULL
  invisible(utils::capture.output(
    out <- build_signal_df_tx(mapped2, toy_annot, readlengths = 27,
                              upstream = c(start = 3, stop = 5),
                              downstream = c(start = 6, stop = 2), min_nonzero = 3)
  ))
  expect_equal(range(out$position[out$feature == "start"]), c(-3, 8))   # 3 + 3 + 6 = 12 positions
  expect_equal(range(out$position[out$feature == "stop"]),  c(-5, 4))   # 5 + 3 + 2 = 10 positions
})

test_that("a named window needs a value for every feature", {
  expect_error(
    build_signal_df_tx(toy_mapped, toy_annot, readlengths = 27,
                       upstream = c(start = 3), downstream = 3),
    "stop"
  )
})


# t1: complete start window with reads at 3 positions, t2: 5' UTR too short, t3: reads at 1 position
vt_tx <- data.frame(transcript_id = c("t1", "t2", "t3"),
                    utr5_len = c(10L, 2L, 10L), cds_len = 30L, utr3_len = 10L)
vt_mapped <- list(s1 = data.frame(transcript_id = c("t1", "t1", "t1", "t3"),
                                  tx_pos = c(9L, 11L, 14L, 12L), readlength = 27L,
                                  count = c(2, 3, 1, 5)))

vt_annot <- list(tx_info = vt_tx)

test_that("verbose prints why transcripts have no window and a table of the sites kept", {
  out <- utils::capture.output(
    res <- build_signal_df_tx(vt_mapped, vt_annot, readlengths = 27, features = "start",
                              upstream = 3, downstream = 3, min_nonzero = 3)
  )
  expect_true(any(grepl("2 of 3 transcripts have a complete window", out)))
  expect_true(any(grepl("5' UTR < 3 nt: 1", out)))            # t2 is too short
  expect_true(any(grepl("complete window: start 2", out)))
  expect_true(any(grepl("s1 +1", out)))                       # t1 kept, t3 has reads at 1 position only
  expect_equal(unique(res$n_sites), 1)
})

test_that("verbose = FALSE prints nothing", {
  expect_length(utils::capture.output(invisible(
    build_signal_df_tx(vt_mapped, vt_annot, readlengths = 27, features = "start",
                       upstream = 3, downstream = 3, min_nonzero = 3, verbose = FALSE)
  )), 0)
})
