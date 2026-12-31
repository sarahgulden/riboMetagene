# toy table: two transcripts per sample, regions 5UTR (100 nt), CDS (300 nt), 3UTR (200 nt)
make_rc <- function(sample, cds1, cds2) {
  data.frame(sample_name = sample,
             transcript_id = rep(c("t1", "t2"), each = 3),
             region = rep(c("5UTR", "CDS", "3UTR"), times = 2),
             region_length = rep(c(100, 300, 200), times = 2),
             n = c(10, cds1, 4,   2, cds2, 1),
             stringsAsFactors = FALSE)
}
rc_ribo <- rbind(make_rc("s1", 90, 5), make_rc("s2", 40, 40))
rc_rna  <- rbind(make_rc("a1", 50, 50), make_rc("a2", 50, 50))
smp <- data.frame(sample_name = c("s1", "s2"), rna_sample = c("a1", "a2"),
                  tissue = c("K", "L"), stringsAsFactors = FALSE)

test_that("ribosome_density pools the transcripts that have enough CDS counts", {
  res <- ribosome_density(rc_ribo, min_cds_counts = 10, verbose = FALSE)

  r1 <- res[res$sample_name == "s1", ]            # t2 has only 5 CDS counts: not used
  expect_equal(r1$region, c("5UTR", "CDS", "3UTR"))
  expect_equal(r1$density_per_kb, c(100, 300, 20))
  expect_equal(r1$relative_to_cds, c(1/3, 1, 1/15))
  expect_equal(r1$n_transcripts, c(1, 1, 1))

  r2 <- res[res$sample_name == "s2", ]            # both transcripts used
  expect_equal(r2$density_per_kb[1], 12 / 200 * 1000)
  expect_equal(r2$relative_to_cds[1], (12 / 200) / (80 / 600))
  expect_equal(r2$n_transcripts, c(2, 2, 2))
})

test_that("ribosome_density adds the RNA-seq samples and the experiment columns", {
  res <- ribosome_density(rc_ribo, rc_rna, smp, verbose = FALSE)
  expect_equal(nrow(res), 12)                     # 2 assays x 2 samples x 3 regions
  expect_equal(sort(unique(res$assay)), c("RNA", "Ribo"))
  expect_equal(unique(res$tissue[res$sample_name == "a2"]), "L")   # RNA gets the pair's value
  expect_equal(unique(res$tissue[res$sample_name == "s1"]), "K")
  expect_false("rna_sample" %in% colnames(res))
})

test_that("ribosome_density is silent with verbose = FALSE and talks otherwise", {
  expect_silent(ribosome_density(rc_ribo, verbose = FALSE))
  expect_message(ribosome_density(rc_ribo), "transcripts per sample")
})

test_that("ribosome_density gives clear errors", {
  expect_error(ribosome_density(rc_ribo, rc_rna, verbose = FALSE), "needs 'samples'")
  expect_error(ribosome_density(data.frame(a = 1), verbose = FALSE), "region_counts")
  bad <- smp; bad$sample_name[2] <- "zz"
  expect_error(ribosome_density(rc_ribo, rc_rna, bad, verbose = FALSE), "missing in 'samples': s2")
})
