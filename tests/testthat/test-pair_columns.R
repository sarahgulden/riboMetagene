# Two Ribo-seq samples with their RNA-seq partners; the result has the samples in another order
smp <- data.frame(sample_name = c("r1", "r2"), rna_sample = c("a1", "a2"), filepath = "x",
                  tissue = c("Kidney", "Liver"), months = c(3, 20), stringsAsFactors = FALSE)
res <- data.frame(sample_name = c("r2", "r1", "a2", "a1"), assay = c("Ribo", "Ribo", "RNA", "RNA"),
                  n = 1:4, stringsAsFactors = FALSE)

test_that("RNA-seq samples get the columns of their Ribo-seq partner", {
  out <- add_pair_columns(res, smp)
  expect_equal(colnames(out), c("sample_name", "assay", "n", "tissue", "months"))
  expect_equal(out$sample_name, res$sample_name)            # own names and order are kept
  expect_equal(out$tissue, c("Liver", "Kidney", "Liver", "Kidney"))
  expect_equal(out$months, c(20, 3, 20, 3))
  expect_equal(add_pair_columns(res, NULL), res)
})

test_that("the pair column can have another name, and is only needed for RNA-seq rows", {
  other <- smp
  names(other)[2] <- "partner"
  expect_equal(add_pair_columns(res, other, pair_col = "partner"), add_pair_columns(res, smp))
  expect_error(add_pair_columns(res, other), "needs the column 'rna_sample'")
  expect_equal(add_pair_columns(res[1:2, ], smp[-2])$tissue, c("Liver", "Kidney"))
})

test_that("problems in the sample table give clear errors", {
  expect_error(add_pair_columns(res, smp[1, ]), "RNA-seq samples are missing in samples\\$rna_sample: a2")
  expect_error(add_pair_columns(res[1:2, ], smp[1, ]), "missing in 'samples': r2")
  expect_error(add_pair_columns(res, smp[c(1, 1, 2), ]), "more than once: r1")
  expect_error(add_pair_columns(res, cbind(smp, n = 1)), "rename these columns.*: n")
})

test_that("transcript_dominance adds the experiment columns to both types of table", {
  rc <- data.frame(sample_name = rep(c("r2", "r1"), each = 2), transcript_id = c("t1", "t2"),
                   region = "CDS", region_length = 300, n = c(70, 30, 20, 80), stringsAsFactors = FALSE)
  rna <- rc
  rna$sample_name <- rep(c("a2", "a1"), each = 2)
  for (what in c("summary", "top")) {
    out  <- transcript_dominance(rc, rna, n = 2, what = what, samples = smp, verbose = FALSE)
    want <- ifelse(out$sample_name %in% c("r1", "a1"), "Kidney", "Liver")
    expect_equal(out$tissue, want)
    expect_setequal(out$sample_name, c("r1", "r2", "a1", "a2"))
  }
})
