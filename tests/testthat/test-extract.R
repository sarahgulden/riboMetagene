# A small BAM file: three reads of 5 nt. r1 (+, position 10) and r2 (-, positions 20 to 24) map
# once, r3 (+, position 10) maps twice (NH = 2)
make_bam <- function(dir) {
  sam <- file.path(dir, "s1.sam")
  writeLines(c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:1000",
               "r1\t0\tchr1\t10\t255\t5M\t*\t0\t0\tACGTA\tIIIII\tNH:i:1",
               "r3\t0\tchr1\t10\t255\t5M\t*\t0\t0\tACGTA\tIIIII\tNH:i:2",
               "r2\t16\tchr1\t20\t255\t5M\t*\t0\t0\tACGTA\tIIIII\tNH:i:1"), sam)
  Rsamtools::asBam(sam, file.path(dir, "s1"), indexDestination = FALSE)
}

test_that("extract_5prime keeps the 5' ends and does not mix settings of unique_only", {
  dir <- tempfile("bam")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  make_bam(dir)
  samples <- list_bam_samples(dir)
  out     <- file.path(dir, "tables")
  run     <- function(...) suppressMessages(extract_5prime(samples, out_dir = out, ...))$s1

  tab <- run()
  expect_equal(tab$pos[tab$strand == "+"], 10)
  expect_equal(tab$count[tab$strand == "+"], 2)         # r1 and r3
  expect_equal(tab$pos[tab$strand == "-"], 24)          # the 5' end of a - read is on the right
  expect_equal(unique(tab$readlength), 5)

  # the same setting loads the saved table, another setting stops
  expect_equal(run(), tab)
  expect_says(extract_5prime(samples, out_dir = out), "Found a saved table")
  expect_error(run(unique_only = TRUE), "made with unique_only = FALSE")

  # without the saved tables, unique_only removes r3
  uni <- suppressMessages(extract_5prime(samples, unique_only = TRUE))$s1
  expect_equal(uni$count[uni$strand == "+"], 1)
})

test_that("a table saved by an older version is loaded with a note", {
  dir <- tempfile("old")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  old <- data.frame(chr = "chr1", pos = 1, strand = "+", readlength = 28, count = 3)
  saveRDS(old, file.path(dir, "s1.rds"))
  samples <- data.frame(sample_name = "s1", filepath = "none.bam")
  expect_says(res <- extract_5prime(samples, out_dir = dir), "older file")
  expect_equal(res$s1, old)
})

test_that("both functions make the same number of controls per site", {
  expect_equal(formals(make_control_sites)$per_site, formals(site_profiles)$per_site)
})
