# Three small samples: s1 and s2 peak at -2, s3 (Liver) peaks at -3
make_sig <- function(sample, tissue, peak) {
  pos <- -3:2
  data.frame(sample_name = sample, tissue = tissue, feature = "start",
             readlength = 28, position = pos,
             signal = ifelse(pos == peak, 1, 0.2),
             n_sites = 100, raw_count = 50)
}
sig <- rbind(make_sig("s1", "Kidney", -2),
             make_sig("s2", "Liver",  -2),
             make_sig("s3", "Liver",  -3))
sig$batch <- ifelse(sig$sample_name == "s1", "A", "B")

test_that("peak_vote_table counts one vote per sample and marks the winner", {
  tab <- peak_vote_table(sig)
  expect_equal(tab$position, c(-2, -3))
  expect_equal(tab$n_samples, c(2, 1))
  expect_equal(tab$share, c(66.7, 33.3))
  expect_equal(tab$winner, c(TRUE, FALSE))
})

test_that("peak_vote_table with offset_by votes within groups, ties go to the more negative position", {
  tab <- peak_vote_table(sig, offset_by = "tissue")
  liver <- tab[tab$tissue == "Liver" & tab$winner, ]
  expect_equal(liver$position, -3)               # -2 and -3 tie, -3 wins
  expect_error(peak_vote_table(sig, offset_by = "nope"), "not found")
})

test_that("peak_vote_table accepts several offset_by columns", {
  tab <- peak_vote_table(sig, offset_by = c("tissue", "batch"))
  expect_true(all(c("tissue", "batch") %in% names(tab)))
  expect_equal(nrow(tab[tab$winner, ]), 2)       # Kidney | A and Liver | B
})

test_that("peak_vote_table agrees with find_psite_offsets", {
  tab <- peak_vote_table(sig, offset_by = "tissue")
  off <- suppressWarnings(capture.output(
    res <- find_psite_offsets(sig, offset_by = "tissue")))
  win <- tab[tab$winner, ]
  expect_equal(win$position[order(win$tissue)], res$peak_position[order(res$tissue)])
})

test_that("plot_top_upstream_peaks marks the winning position in the panel title", {
  p <- plot_top_upstream_peaks(sig)
  expect_s3_class(p, "ggplot")
  expect_equal(levels(p$data$panel), "28 nt (offset -2)")
  expect_equal(p$layers[[2]]$data$xint, -2)
  expect_error(plot_top_upstream_peaks(sig, offset_by = "nope"), "not found")
})

test_that("plot_top_upstream_peaks draws one dashed line per group with offset_by", {
  p <- plot_top_upstream_peaks(sig, offset_by = "tissue")
  expect_equal(levels(p$data$panel), "28 nt (Kidney: -2, Liver: -3)")
  expect_equal(p$layers[[2]]$data$xint, c(-2, -3))
})
