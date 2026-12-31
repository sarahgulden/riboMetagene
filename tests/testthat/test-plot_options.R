# Two samples per tissue, two transcripts
te <- expand.grid(transcript_id = c("t1", "t2"), sample_name = c("a", "b", "c", "d"), stringsAsFactors = FALSE)
te$tissue   <- ifelse(te$sample_name %in% c("a", "b"), "Kidney", "Liver")
te$ribo_cpm <- seq(10, 80, by = 10)
te$rna_cpm  <- 20
te$log2_te  <- log2(te$ribo_cpm / te$rna_cpm)

test_that("the TE scatter plot has one panel per facet_by value, by default one per sample", {
  expect_equal(levels(plot_te(te, type = "scatter")$data$panel), c("a", "b", "c", "d"))
  p <- plot_te(te, type = "scatter", facet_by = "tissue")
  expect_equal(levels(p$data$panel), c("Kidney", "Liver"))
  # t1 in Kidney: mean of the samples a (10) and b (30)
  expect_equal(p$data$ribo_cpm[p$data$panel == "Kidney" & p$data$transcript_id == "t1"], 20)
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("group_by and facet_by explain in which view they are used", {
  expect_error(plot_te(te, group_by = "tissue", type = "scatter"), "Use 'facet_by'")
  expect_warning(plot_te(te, facet_by = "tissue"), "only used in the scatter plot")
  expect_no_warning(plot_te(te, group_by = "tissue"))
})

test_that("Ribo-seq comes before RNA-seq in the plots", {
  both <- c("Ribo", "RNA")
  dens <- expand.grid(sample_name = "a", assay = c("RNA", "Ribo"), region = c("5UTR", "3UTR"),
                      stringsAsFactors = FALSE)
  dens$relative_to_cds <- 0.1
  dom  <- data.frame(sample_name = c("x", "a"), assay = c("RNA", "Ribo"), n_top = 10,
                     top1_share = 5, top_n_share = 50)
  rc   <- data.frame(sample_name = "a", region = c("5UTR", "CDS", "3UTR"), n = c(1, 8, 1))
  rna  <- transform(rc, sample_name = "x")
  prof <- expand.grid(position = 1:3, assay = c("RNA", "Ribo"), group = "g", stringsAsFactors = FALSE)
  prof$region <- c("5UTR", "CDS", "3UTR")[prof$position]
  prof$value  <- 1

  expect_equal(levels(plot_density(dens)$data$assay), both)
  expect_equal(levels(plot_dominance(dom)$data$assay), both)
  smp <- data.frame(sample_name = "a", rna_sample = "x")
  expect_equal(levels(plot_region_share(rc, rna, smp)$data$assay), both)
  expect_equal(levels(plot_profile(prof)$data$assay), both)
})

test_that("plot_peak_votes labels only whole positions", {
  votes <- data.frame(readlength = 28, position = c(-12, -11), n_samples = c(6, 2),
                      share = c(75, 25), winner = c(TRUE, FALSE))
  for (v in list(votes, cbind(votes, tissue = "Kidney"))) {
    x  <- ggplot2::ggplot_build(plot_peak_votes(v))$layout$panel_params[[1]]$x
    br <- x$breaks[!is.na(x$breaks)]
    expect_equal(as.numeric(br), c(-12, -11))
  }
})
