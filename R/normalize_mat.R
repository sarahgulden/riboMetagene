# internal: min-max normalization of every row (site) of a signal matrix (rows = sites, columns =
# positions in the window). The lowest value of a site becomes 0 and the highest 1, so every site
# counts equally, whatever its read number. A site with the same value everywhere becomes 0
normalize_mat <- function(mat) {
  lowest <- apply(mat, 1, min)
  range  <- apply(mat, 1, max) - lowest
  range[range == 0] <- 1
  (mat - lowest) / range
}
