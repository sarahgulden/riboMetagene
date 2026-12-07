ctrl_tx <- data.frame(transcript_id = "t1", utr5_len = 19L, cds_len = 300L, utr3_len = 50L)
# s: CDS site at cds_pos 81 (frame 2); u: site in the 3' UTR; r: another real CDS site
ctrl_sites <- data.frame(site_id = c("s", "u", "r"), transcript_id = "t1",
                         tx_pos = c(100L, 340L, 130L),
                         cds_pos = c(81L, 321L, 111L),
                         region = c("CDS", "3UTR", "CDS"), stringsAsFactors = FALSE)


ctrl_annot <- list(tx_info = ctrl_tx)

quiet_ctrl <- function(...) {
  out <- NULL
  invisible(utils::capture.output(out <- make_control_sites(ctrl_sites, ctrl_annot, ...)))
  out
}

test_that("controls are in the same frame, at the right distance and inside the CDS", {
  ctrl <- quiet_ctrl(per_site = 5, min_shift = 30, max_shift = 90, margin = 30)
  s <- ctrl[ctrl$site_of == "s", ]
  expect_equal(nrow(s), 5)
  expect_true(all(s$frame == 2))                          # the frame of the site
  d <- abs(s$tx_pos - 100)
  expect_true(all(d >= 30 & d <= 90 & d %% 3 == 0))
  expect_true(all(s$cds_pos > 30 & s$cds_pos <= 270))     # at least 30 nt inside the CDS
  expect_false(anyDuplicated(s$tx_pos) > 0)
})

test_that("sites outside the CDS get no controls and controls never sit on a real site", {
  ctrl <- quiet_ctrl(per_site = 1000, min_shift = 30, max_shift = 90, margin = 30)
  expect_false("u" %in% ctrl$site_of)
  expect_false(any(paste(ctrl$transcript_id, ctrl$tx_pos) %in%
                     paste(ctrl_sites$transcript_id, ctrl_sites$tx_pos)))
})

test_that("the same seed gives the same controls", {
  expect_equal(quiet_ctrl(seed = 5)$tx_pos, quiet_ctrl(seed = 5)$tx_pos)
})
