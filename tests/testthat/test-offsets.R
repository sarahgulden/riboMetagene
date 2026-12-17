# toy data: five samples in two groups ("prep"); group p1 has its start-codon peak at -3, p2 at -4
make_signal <- function(sample, prep, peak, readlength = 28) {
  pos <- -5:5
  data.frame(sample_name = sample, prep = prep, feature = "start", readlength = readlength,
             position = pos, signal = ifelse(pos == peak, 1, 0.1), stringsAsFactors = FALSE)
}
toy <- rbind(make_signal("A1", "p1", -3), make_signal("A2", "p1", -3), make_signal("A3", "p1", -3),
             make_signal("B1", "p2", -4), make_signal("B2", "p2", -4))

# run a function and throw away what it prints
quiet <- function(expr) { out <- NULL; utils::capture.output(out <- expr); out }

test_that("by default all samples share one offset per read length (the most common peak)", {
  off <- quiet(find_psite_offsets(toy))
  expect_equal(nrow(off), 1)
  expect_equal(off$peak_position, -3)          # 3 votes for -3, 2 for -4
})

test_that("offsets per group and per sample", {
  by_prep <- quiet(find_psite_offsets(toy, offset_by = "prep"))
  expect_equal(nrow(by_prep), 2)
  expect_equal(by_prep$peak_position[by_prep$prep == "p1"], -3)
  expect_equal(by_prep$peak_position[by_prep$prep == "p2"], -4)

  by_sample <- quiet(find_psite_offsets(toy, offset_by = "sample_name"))
  expect_equal(nrow(by_sample), 5)
  expect_equal(by_sample$peak_position[by_sample$sample_name == "B1"], -4)
})

test_that("a missing offset_by column gives a clear error", {
  expect_error(quiet(find_psite_offsets(toy, offset_by = "nope")), "not found")
})

test_that("ties are resolved towards the more negative position", {
  two <- rbind(make_signal("A1", "p1", -3), make_signal("B1", "p2", -4))
  expect_equal(quiet(find_psite_offsets(two))$peak_position, -4)
})

test_that("the correction moves every sample's peak to position 0", {
  by_prep <- quiet(find_psite_offsets(toy, offset_by = "prep"))
  corr <- apply_psite_correction(toy, by_prep, trim_edges = FALSE)
  expect_equal(nrow(corr), nrow(toy))
  expect_true(all(corr$position_corrected[corr$sample_name == "A1" & corr$position == -3] == 0))
  expect_true(all(corr$position_corrected[corr$sample_name == "B1" & corr$position == -4] == 0))
})

test_that("select_readlengths judges agreement with the offsets that apply to each sample", {

  samples <- c("A1", "A2", "A3", "B1", "B2")

  # toy output of psite_frames() for read length 28: for every sample, the fractions of the
  # three frames. 'dominant' says which frame has the largest fraction in each sample
  make_frames <- function(dominant) {
    do.call(rbind, lapply(seq_along(samples), function(i) {
      fractions <- c(0.2, 0.2, 0.2)
      fractions[dominant[i] + 1] <- 0.6          # the dominant frame gets the big share
      data.frame(sample_name = samples[i], readlength = 28, frame = 0:2,
                 n = fractions * 100, fraction = fractions)
    }))
  }
  frames <- make_frames(dominant = c(0, 0, 0, 0, 0))   # frame 0 dominant everywhere

  global  <- quiet(find_psite_offsets(toy))
  by_prep <- quiet(find_psite_offsets(toy, offset_by = "prep"))

  # shared offset: only 3 of 5 samples are at it (0.6 < 0.9), so 28 nt is not suggested
  expect_length(quiet(select_readlengths(global, frames)), 0)
  # offsets per prep: every sample is at its own group's offset, so 28 nt is suggested
  expect_equal(quiet(select_readlengths(by_prep, frames)), 28)
  # frame 0 has to be dominant as well: here it is dominant in only 1 of 5 samples
  bad_frames <- make_frames(dominant = c(1, 1, 1, 1, 0))
  expect_length(quiet(select_readlengths(by_prep, bad_frames)), 0)
})
