# One sample, read lengths 27 (offset -11) and 28 (offset -12); the windows of start and stop differ
sig <- rbind(
  expand.grid(sample_name = "s1", feature = "start", readlength = c(27, 28),
              position = -3:3, stringsAsFactors = FALSE),
  expand.grid(sample_name = "s1", feature = "stop", readlength = c(27, 28),
              position = -5:1, stringsAsFactors = FALSE))
sig$signal <- 1
offs <- data.frame(readlength = c(27, 28), peak_position = c(-11, -12))

run_correction <- function(...) {
  out <- NULL
  invisible(utils::capture.output(out <- apply_psite_correction(...)))
  out
}

test_that("position_corrected is position minus the offset", {
  out <- run_correction(sig, offs, trim_edges = FALSE)
  expect_equal(range(out$position_corrected[out$feature == "start"]), c(8, 15))
  expect_equal(out$position_corrected[out$readlength == 28 & out$position == 0 &
                                        out$feature == "start"], 12)
})

test_that("trim_edges keeps the common range of every feature separately", {
  out <- run_correction(sig, offs, trim_edges = TRUE)
  expect_equal(range(out$position_corrected[out$feature == "start"]), c(9, 14))   # 27: 8..14, 28: 9..15
  expect_equal(range(out$position_corrected[out$feature == "stop"]),  c(7, 12))   # 27: 6..12, 28: 7..13
})

test_that("read lengths without an offset get NA, or are removed by trimming", {
  sig29 <- sig
  sig29$readlength[sig29$readlength == 28] <- 29
  out <- run_correction(sig29, offs, trim_edges = FALSE)
  expect_true(all(is.na(out$position_corrected[out$readlength == 29])))
  out <- run_correction(sig29, offs, trim_edges = TRUE)
  expect_false(29 %in% out$readlength)
})
