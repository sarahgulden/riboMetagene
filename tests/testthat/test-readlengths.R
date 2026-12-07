# Toy QC table: two samples with the same read length composition (in % of the reads)
make_qc <- function(pct) {
  data.frame(sample_name = rep(c("s1", "s2"), each = length(pct)),
             readlength  = rep(as.integer(names(pct)), 2),
             pct         = rep(unname(pct), 2))
}
qc_a <- make_qc(c("26" = 4, "27" = 30, "28" = 40, "29" = 20, "30" = 6))
# most common: 28 (40), 27 (30), 29 (20), 30 (6), 26 (4)

qc_b <- make_qc(c("26" = 10, "27" = 36, "28" = 5, "29" = 34, "30" = 15))
# most common: 27 (36), 29 (34), 30 (15), 26 (10), 28 (5): the top 2 are not neighbours

suggest_quiet <- function(...) {
  out <- NULL
  invisible(utils::capture.output(out <- suggest_readlengths(...)))
  out
}

test_that("cutoff takes the most common read lengths until the share is reached", {
  expect_equal(suggest_quiet(qc_a, cutoff = 0.9), 27:29)     # 40 + 30 + 20 = 90 %
  expect_equal(suggest_quiet(qc_a, cutoff = 0.7), 27:28)     # 40 + 30 = 70 %
})

test_that("n takes the n most common read lengths", {
  expect_equal(suggest_quiet(qc_a, n = 2), 27:28)
  expect_equal(suggest_quiet(qc_a, n = 4), 27:30)
})

test_that("without cutoff and n, the cutoff of 0.9 is used", {
  expect_equal(suggest_quiet(qc_a), suggest_quiet(qc_a, cutoff = 0.9))
})

test_that("contiguous fills gaps, and FALSE returns the single read lengths", {
  expect_equal(suggest_quiet(qc_b, n = 2), 27:29)
  expect_equal(suggest_quiet(qc_b, n = 2, contiguous = FALSE), c(27L, 29L))
})

test_that("cutoff and n together give an error", {
  expect_error(suggest_quiet(qc_a, cutoff = 0.9, n = 5), "either 'cutoff'")
})

test_that("wrong values give a clear error", {
  expect_error(suggest_quiet(qc_a, cutoff = 90), "between 0 and 1")
  expect_error(suggest_quiet(qc_a, n = 0), "'n' has to be")
})

test_that("the old 'method' argument is gone", {
  expect_error(suggest_quiet(qc_a, method = "top_n"), "unused argument")
})

test_that("the message names the rule", {
  expect_output(suggest_readlengths(qc_a, n = 2), "the 2 most common read lengths")
  expect_output(suggest_readlengths(qc_a, cutoff = 0.9), "up to 90% of the reads")
})
