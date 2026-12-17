# toy region_counts table: three transcripts in two samples; the UTR rows must be ignored
rc <- rbind(
  data.frame(sample_name = "s1", transcript_id = c("t1", "t2", "t3"), region = "CDS",
             region_length = 300, n = c(70, 20, 10), stringsAsFactors = FALSE),
  data.frame(sample_name = "s1", transcript_id = "t3", region = "5UTR",
             region_length = 100, n = 100, stringsAsFactors = FALSE),
  data.frame(sample_name = "s2", transcript_id = c("t1", "t2", "t3"), region = "CDS",
             region_length = 300, n = c(25, 25, 50), stringsAsFactors = FALSE))
annot <- list(tx_info = data.frame(transcript_id = c("t1", "t2", "t3"), gene_id = c("g1", "g2", "g3"),
                                   tx_length = 500, utr5_len = 100, cds_len = 300, utr3_len = 100,
                                   stringsAsFactors = FALSE))
smp <- data.frame(sample_name = c("s2", "s1"), tissue = c("L", "K"), stringsAsFactors = FALSE)

test_that("transcript_dominance gives the shares of the CDS counts per sample", {
  dom <- transcript_dominance(rc, n = 2, verbose = FALSE)
  expect_equal(nrow(dom), 2)
  expect_equal(dom$cds_counts, c(100, 100))                 # UTR counts are not used
  expect_equal(dom$top1_transcript, c("t1", "t3"))
  expect_equal(dom$top1_share, c(70, 50))
  expect_equal(dom$top_n_share, c(90, 75))
  expect_equal(dom$n_top, c(2, 2))
})

test_that("n larger than the number of transcripts gives 100 percent", {
  dom <- transcript_dominance(rc, n = 10, verbose = FALSE)
  expect_equal(dom$top_n_share, c(100, 100))
})

test_that("what = 'top' lists the most abundant transcripts", {
  top <- transcript_dominance(rc, n = 2, what = "top", annot = annot)
  expect_equal(nrow(top), 4)
  s1 <- top[top$sample_name == "s1", ]
  expect_equal(s1$transcript_id, c("t1", "t2"))
  expect_equal(s1$share, c(70, 20))
  expect_equal(s1$cumulative_share, c(70, 90))
  expect_equal(s1$gene_id, c("g1", "g2"))
})

test_that("gene and experiment columns are added in the right rows", {
  dom <- transcript_dominance(rc, annot = annot, samples = smp, verbose = FALSE)
  expect_equal(dom$top1_gene, c("g1", "g3"))                # s1, s2
  expect_equal(dom$tissue, c("K", "L"))                     # samples are in another order
})

test_that("transcript_dominance is silent with verbose = FALSE and talks otherwise", {
  expect_silent(transcript_dominance(rc, verbose = FALSE))
  expect_message(transcript_dominance(rc), "top1_share")
  expect_error(transcript_dominance(data.frame(a = 1)), "region_counts")
})

test_that("plot_dominance draws one dot per sample and measure", {
  dom <- transcript_dominance(rc, n = 2, samples = smp, verbose = FALSE)
  p <- plot_dominance(dom, color_by = "tissue")
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 4)                             # 2 samples x 2 measures
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  expect_error(plot_dominance(data.frame(a = 1)), "transcript_dominance")
})
