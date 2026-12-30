# Two samples: a (3 months, young) and b (20 months, old)
months <- c(a = 3, b = 20)
ages   <- factor(c(a = "young", b = "old"), levels = c("young", "old"))

test_that("group_factor sorts numbers as numbers and keeps the order of factors", {
  d <- data.frame(months = c(20, 3, 20), age = factor(c("old", "young", "old"), levels = c("young", "old")))
  expect_equal(levels(group_factor(d, "months")), c("3", "20"))
  expect_equal(as.character(group_factor(d, "months")), c("20", "3", "20"))
  expect_equal(levels(group_factor(d, "age")), c("young", "old"))
})

test_that("group_factor pastes several columns and works without columns", {
  d <- data.frame(tissue = c("Liver", "Kidney", "Kidney"), months = c(3, 20, 3))
  expect_equal(levels(group_factor(d, c("tissue", "months"))), c("Kidney_3", "Kidney_20", "Liver_3"))
  expect_equal(levels(group_factor(d)), "all samples")
  expect_equal(as.character(group_factor(d, character(0))), rep("all samples", 3))
})

test_that("plot_metagene keeps the order of a factor", {
  d <- expand.grid(sample_name = c("a", "b"), readlength = 27, position_corrected = 1:2,
                   stringsAsFactors = FALSE)
  d$feature <- "start"
  d$signal  <- 1
  d$age     <- ages[d$sample_name]
  p <- plot_metagene(d, color_by = "age", verbose = FALSE)
  expect_equal(levels(p$data$group), c("young", "old"))
})

test_that("plot_readlength_line can be drawn with numeric groups", {
  qc <- data.frame(sample_name = rep(c("a", "b"), each = 3), readlength = rep(27:29, 2),
                   pct = c(20, 50, 30, 25, 45, 30))
  qc$months <- months[qc$sample_name]
  p <- plot_readlength_line(qc, color_by = "months")
  expect_equal(levels(p$data$group), c("3", "20"))
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("the bar plot of plot_frames has one group per number", {
  fr <- data.frame(sample_name = rep(c("a", "b"), each = 3), readlength = 28, frame = rep(0:2, 2),
                   n = c(60, 20, 20, 70, 20, 10), fraction = c(0.6, 0.2, 0.2, 0.7, 0.2, 0.1))
  fr$months <- months[fr$sample_name]
  p <- plot_frames(fr, type = "bar", color_by = "months")
  expect_equal(levels(p$data$group), c("3", "20"))
  expect_equal(p$data$fraction[p$data$group == "20" & p$data$frame == 0], 0.7)
})

test_that("the offset vote plots use the same labels and order as the other plots", {
  make_sig <- function(sample, months, peak) {
    data.frame(sample_name = sample, tissue = "Kidney", months = months, feature = "start",
               readlength = 28, position = -3:2, signal = ifelse(-3:2 == peak, 1, 0.2),
               raw_count = 50, stringsAsFactors = FALSE)
  }
  sig   <- rbind(make_sig("a", 3, -2), make_sig("b", 20, -3))
  by    <- c("tissue", "months")
  title <- "28 nt (Kidney_3: -2, Kidney_20: -3)"

  p_votes <- plot_peak_votes(peak_vote_table(sig, offset_by = by))
  p_lines <- plot_top_upstream_peaks(sig, offset_by = by)
  for (p in list(p_votes, p_lines)) {
    expect_equal(levels(p$data$group), c("Kidney_3", "Kidney_20"))
    expect_equal(levels(p$data$panel), title)
    expect_no_error(ggplot2::ggplot_build(p))
  }
})
