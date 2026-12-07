test_that("check_annot accepts the annotation list and explains wrong input", {
  ok <- list(exons_tx = 1, tx_info = 2)
  expect_true(check_annot(ok, "tx_info"))
  expect_true(check_annot(ok, c("exons_tx", "tx_info")))
  # a loose table (the old way of calling) is not accepted
  expect_error(check_annot(data.frame(transcript_id = "t1"), "tx_info"), "prepare_annotation")
  # an element is missing
  expect_error(check_annot(list(tx_info = 2), "exons_tx"), "exons_tx")
})
