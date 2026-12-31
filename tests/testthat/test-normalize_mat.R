test_that("normalize_mat scales every site from 0 to 1", {
  mat <- rbind(c(0, 5, 10), c(2, 2, 4), c(3, 3, 3))
  expect_equal(normalize_mat(mat), rbind(c(0, 0.5, 1), c(0, 0, 1), c(0, 0, 0)))
  expect_equal(normalize_mat(mat[1, , drop = FALSE]), rbind(c(0, 0.5, 1)))      # a single site
})
