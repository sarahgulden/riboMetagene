# one transcript: 10 nt 5' UTR, 300 nt CDS, 10 nt 3' UTR; reads at every position, with a
# 3-nt rhythm so that the profiles are not constant
sp_annot <- list(tx_info = data.frame(transcript_id = "t1", utr5_len = 10L, cds_len = 300L,
                                      utr3_len = 10L))
sp_mapped  <- list(s1 = data.frame(transcript_id = "t1", tx_pos = 1:320, readlength = 27L,
                                   count = 1 + 4 * (1:320 %% 3 == 0)))
sp_sites   <- data.frame(site_id = c("s1", "s2"), transcript_id = "t1",
                         tx_pos = c(110L, 140L), region = "CDS",
                         cds_pos = c(100L, 130L), frame = c(0L, 0L), stringsAsFactors = FALSE)
sp_offsets <- data.frame(readlength = 27L, peak_position = -12L)
sp_samples <- data.frame(sample_name = "s1", tissue = "K", stringsAsFactors = FALSE)

run_sp <- function(cds_margin = 3, ...) {
  out <- NULL
  invisible(utils::capture.output(
    out <- site_profiles(sp_mapped, sp_sites, sp_annot, sp_offsets, readlengths = 27,
                         samples = sp_samples, set = "m6A", upstream = 3, downstream = 3,
                         cds_margin = cds_margin, per_site = 5, ...)
  ))
  out
}

test_that("the wrapper returns the sites and the controls, corrected and ready to plot", {
  res <- run_sp()
  expect_setequal(unique(res$corrected$set), c("m6A", "control"))
  expect_equal(nrow(res$sites), 2)
  expect_equal(nrow(res$controls), 10)                      # 5 per site
  # window -3..3, shifted by the offset -12: corrected positions 9..15
  expect_equal(range(res$corrected$position_corrected), c(9, 15))
  expect_true(all(c("tissue", "n_sites", "raw_count") %in% colnames(res$corrected)))
  expect_equal(res$readlengths, 27)
})

test_that("one_per_transcript keeps one site and makes the controls from it", {
  res <- run_sp(one_per_transcript = TRUE)
  expect_equal(nrow(res$sites), 1)
  expect_equal(nrow(res$controls), 5)
  expect_true(all(res$controls$site_of == res$sites$site_id))
})

test_that("a read length without an offset gives an error", {
  expect_error(
    site_profiles(sp_mapped, sp_sites, sp_annot, sp_offsets, readlengths = 28),
    "No offset")
})

test_that("the controls respect the margin of the sites", {
  res <- run_sp(cds_margin = 50)
  expect_true(all(res$controls$cds_pos > 50 & res$controls$cds_pos <= 300 - 50))
})

test_that("sites in genomic coordinates are mapped inside the wrapper", {
  # the transcript lies on chr1 at 1000-1319 (+ strand), so tx_pos = pos - 999
  full_annot <- list(
    exons_tx = GenomicRanges::GRangesList(
      t1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000, 1319), strand = "+")),
    tx_info = sp_annot$tx_info
  )
  sites_genomic <- data.frame(site_id = c("s1", "s2"), chr = "chr1", pos = c(1109, 1139),
                              strand = "+", stringsAsFactors = FALSE)

  out_g <- NULL
  invisible(utils::capture.output(
    out_g <- site_profiles(sp_mapped, sites_genomic, full_annot, sp_offsets, readlengths = 27,
                           samples = sp_samples, set = "m6A", upstream = 3, downstream = 3,
                           cds_margin = 3, per_site = 5)
  ))
  expect_equal(out_g$sites$tx_pos, c(110, 140))
  expect_equal(out_g$sites$region, c("CDS", "CDS"))

  # the same result as with the sites that were mapped beforehand
  expect_equal(out_g$corrected, run_sp()$corrected)

  # the message says when the sites were already mapped
  expect_output(
    site_profiles(sp_mapped, sp_sites, sp_annot, sp_offsets, readlengths = 27,
                  samples = sp_samples, set = "m6A", upstream = 3, downstream = 3,
                  cds_margin = 3, per_site = 5),
    "already mapped")
})

test_that("a sites table without the expected columns gives the helpful error", {
  bad <- data.frame(site_id = "s1", seqname = "chr1", position = 1109, strand = "+")
  expect_error(
    site_profiles(sp_mapped, bad, sp_annot_full <- list(exons_tx = NULL, tx_info = sp_annot$tx_info),
                  sp_offsets, readlengths = 27),
    "exons_tx|needs the columns chr")
})
