qc   <- data.frame(sample_name = "a", readlength = 27:29, pct = c(20, 50, 30))
fr   <- data.frame(sample_name = "a", readlength = 28, frame = 0:2, n = 1:3, fraction = (1:3) / 6)
dens <- data.frame(sample_name = "a", assay = "Ribo", region = c("5UTR", "3UTR"), relative_to_cds = 0.1)
te   <- data.frame(sample_name = "a", transcript_id = "t1", ribo_cpm = 1, rna_cpm = 1, log2_te = 0)
rc   <- data.frame(sample_name = "a", transcript_id = "t1", region = "CDS", region_length = 300, n = 1)

test_that("check_columns accepts a table that has all the columns", {
  expect_true(check_columns(qc, c("readlength", "pct"), "qc", "readlength_distribution"))
  expect_true(check_columns(qc, "pct", "qc", "readlength_distribution", own = "sample_name"))
})

test_that("a wrong table and a missing column of the user give different messages", {
  expect_error(check_columns(qc, c("pct", "x"), "qc", "make_qc"),
               "'qc' has to be the table from make_qc\\(\\). Missing column\\(s\\): x")
  expect_error(check_columns(list(a = 1), "a", "qc", "make_qc"), "has to be the table from make_qc")
  expect_error(check_columns(qc, "pct", "qc", "make_qc", own = c("pct", "tisue")),
               "not found in 'qc': tisue. Check the spelling")
})

test_that("a typo in a grouping column gives a clear message in the plots", {
  msg <- "not found in '.*': tisue"
  expect_error(plot_readlength_line(qc, color_by = "tisue"), msg)
  expect_error(plot_readlength_heatmap(qc, order_by = "tisue"), msg)
  expect_error(plot_frames(fr, type = "bar", color_by = "tisue"), msg)
  expect_error(plot_frames(fr, type = "heatmap", order_by = "tisue"), msg)
  expect_error(plot_density(dens, group_by = "tisue"), msg)
  expect_error(plot_region_share(rc, group_by = "tisue"), msg)
  expect_error(plot_te(te, group_by = "tisue"), msg)
  expect_error(plot_te(te, facet_by = "tisue", type = "scatter"), msg)
  expect_error(plot_te(te, group_by = "tisue", transcript = "t1"), msg)
})

test_that("a wrong table gives the name of the function that makes the right one", {
  expect_error(plot_density(te), "ribosome_density\\(\\)")
  expect_error(plot_dominance(te), "transcript_dominance\\(what = \"summary\"\\)")
  expect_error(plot_frames(qc), "psite_frames\\(\\)")
  expect_error(plot_profile(te), "region_profile\\(\\)")
  expect_error(plot_peak_votes(te), "peak_vote_table\\(\\)")
  expect_error(plot_region_share(rc, rc_rna = qc, samples = qc), "'rc_rna' has to be .*region_counts\\(\\)")
  expect_error(suggest_readlengths(te), "readlength_distribution\\(\\)")
})

test_that("transcript_dominance explains that annot has to be given by name", {
  expect_error(transcript_dominance(rc, list(tx_info = 1)), "annot = annot")
})
