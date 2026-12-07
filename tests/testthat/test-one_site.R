one_tx <- data.frame(transcript_id = c("t1", "t2"), utr5_len = 10L, cds_len = 300L, utr3_len = 10L)
one_annot <- list(tx_info = one_tx)
# s5 is only 5 nt inside the CDS (too close to the start codon)
one_sites <- data.frame(site_id = paste0("s", 1:5),
                        transcript_id = c("t1", "t1", "t1", "t2", "t2"),
                        tx_pos = c(60L, 80L, 100L, 60L, 15L),
                        cds_pos = c(50L, 70L, 90L, 50L, 5L),
                        region = "CDS", stringsAsFactors = FALSE)

pick_quiet <- function(...) {
  out <- NULL
  invisible(utils::capture.output(out <- one_site_per_transcript(one_sites, one_annot, ...)))
  out
}

test_that("one site per transcript is kept, from the sites that pass the margin", {
  res <- pick_quiet(seed = 1)
  expect_equal(nrow(res), 2)
  expect_equal(sort(res$transcript_id), c("t1", "t2"))
  expect_equal(res$site_id[res$transcript_id == "t2"], "s4")   # s5 is too close to the start codon
  expect_true(res$site_id[res$transcript_id == "t1"] %in% c("s1", "s2", "s3"))
  expect_equal(colnames(res), colnames(one_sites))
})

test_that("the same seed gives the same sites", {
  expect_equal(pick_quiet(seed = 3)$site_id, pick_quiet(seed = 3)$site_id)
})

test_that("the message says how many sites were kept", {
  expect_output(one_site_per_transcript(one_sites, one_annot),
                "Kept one site for each of 2 transcripts \\(from 4 sites\\)")
})
