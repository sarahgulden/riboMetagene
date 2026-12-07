# Two samples (ages 3 and 20), two read lengths, one feature, three positions
toy <- expand.grid(sample_name = c("s1", "s2"), readlength = c(27, 28),
                   position_corrected = -1:1, stringsAsFactors = FALSE)
toy$feature   <- "start"
toy$signal    <- ifelse(toy$sample_name == "s1", 1, 3) + (toy$readlength == 28)
toy$timepoint <- ifelse(toy$sample_name == "s1", 3, 20)
toy$tissue    <- "Kidney"

test_that("plot_metagene averages the read lengths, then the samples of a group", {
  p <- plot_metagene(toy, color_by = "timepoint")
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 6)                                  # 2 groups x 3 positions
  expect_equal(levels(p$data$group), c("3", "20"))               # ages are sorted as numbers
  expect_equal(unique(p$data$y[p$data$group == "3"]),  1.5)      # mean of 1 and 2
  expect_equal(unique(p$data$y[p$data$group == "20"]), 3.5)      # mean of 3 and 4
})

test_that("facet_by = 'readlength' keeps the read lengths apart", {
  p <- plot_metagene(toy, color_by = "timepoint", facet_by = "readlength")
  expect_equal(nrow(p$data), 12)                                 # 2 groups x 2 read lengths x 3 positions
  expect_equal(unique(p$data$y[p$data$group == "3" & p$data$readlength == 27]), 1)
})

test_that("plot_metagene complains about missing columns and empty selections", {
  expect_error(plot_metagene(toy, color_by = "nope"), "not found")
  expect_error(plot_metagene(toy, readlengths = 99), "No rows")
})

test_that("verbose prints how many samples are averaged per group", {
  # both samples have the same age, so they form one group of 2 samples
  same_age <- toy
  same_age$timepoint <- 3
  out <- utils::capture.output(plot_metagene(same_age, color_by = "timepoint"))
  expect_true(any(grepl("Samples averaged per group", out)))
  expect_true(any(grepl("3 +2$", out)))             # timepoint 3: 2 samples

  # different ages: one sample per group
  out <- utils::capture.output(plot_metagene(toy, color_by = "timepoint"))
  expect_true(sum(grepl("^ +(3|20) +1$", out)) == 2)

  # verbose = FALSE prints nothing
  expect_length(utils::capture.output(plot_metagene(toy, color_by = "timepoint", verbose = FALSE)), 0)
})

test_that("legend_key must be line or point", {
  expect_s3_class(plot_metagene(toy, color_by = "timepoint", legend_key = "point", verbose = FALSE), "ggplot")
  expect_error(plot_metagene(toy, color_by = "timepoint", legend_key = "bar", verbose = FALSE))
})


test_that("value = raw_count adds up the read lengths and then averages the samples", {
  rc <- expand.grid(sample_name = c("a", "b"), readlength = c(27, 28),
                    position_corrected = 1:2, stringsAsFactors = FALSE)
  rc$feature   <- "site"
  rc$signal    <- 0.5
  rc$raw_count <- seq_len(nrow(rc))          # a: 1,3 at pos 1 and 5,7 at pos 2; b: 2,4 and 6,8
  rc$timepoint <- ifelse(rc$sample_name == "a", 3, 20)

  p <- plot_metagene(rc, color_by = "timepoint", value = "raw_count", verbose = FALSE)
  expect_equal(sort(p$data$y), c(4, 6, 12, 14))   # a: 1+3, 5+7; b: 2+4, 6+8

  expect_error(plot_metagene(rc, value = "counts", verbose = FALSE))
})

test_that("verbose prints how many sites stand behind the profiles", {
  rc <- expand.grid(sample_name = c("a", "b"), position_corrected = 1:2, stringsAsFactors = FALSE)
  rc$readlength <- 27
  rc$feature    <- "site"
  rc$signal     <- 0.5
  rc$n_sites    <- ifelse(rc$sample_name == "a", 10, 30)
  rc$timepoint  <- ifelse(rc$sample_name == "a", 3, 20)

  # two groups with one sample each
  out <- utils::capture.output(invisible(plot_metagene(rc, color_by = "timepoint")))
  expect_true(any(grepl("Sites per profile", out)))
  expect_true(any(grepl("3 +site +10 +10 +10", out)))
  expect_true(any(grepl("20 +site +30 +30 +30", out)))

  # one group with both samples: median 20, range 10 to 30
  rc$timepoint <- 3
  out <- utils::capture.output(invisible(plot_metagene(rc, color_by = "timepoint")))
  expect_true(any(grepl("3 +site +20 +10 +30", out)))
})
