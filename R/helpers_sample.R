# Sample table -> one row per library (Ribo-seq and RNA-seq below each other).
# The RNA-seq rows get the experiment columns (tissue, months, ...) of their Ribo-seq pair.
# Columns: library, assay ("Ribo" / "RNA"), then all experiment columns of 'samples'.
# @noRd
library_table <- function(samples, pair_col = "rna_sample", rna = TRUE) {
  samples <- as.data.frame(samples)
  if (!"sample_name" %in% colnames(samples)) {
    stop("'samples' needs the column 'sample_name'.", call. = FALSE)
  }
  extra <- samples[, setdiff(colnames(samples), c("sample_name", pair_col)), drop = FALSE]
  rownames(extra) <- NULL
  ribo <- cbind(data.frame(library = as.character(samples$sample_name), assay = "Ribo",
                           stringsAsFactors = FALSE), extra)
  if (!rna) return(ribo)

  if (!pair_col %in% colnames(samples)) {
    stop("'samples' needs the column '", pair_col, "' with the name of the paired RNA-seq sample.",
         call. = FALSE)
  }
  rna_tab <- cbind(data.frame(library = as.character(samples[[pair_col]]), assay = "RNA",
                              stringsAsFactors = FALSE), extra)
  rbind(ribo, rna_tab)
}

# One label per group (several columns are pasted together, e.g. "Kidney_3") as a factor.
# The levels follow the group columns: numbers are sorted as numbers, factors keep their order.
# Without group columns, all rows are in one group called "all samples".
# @noRd
group_factor <- function(d, group_by = NULL) {
  if (length(group_by) == 0) {
    return(factor(rep("all samples", nrow(d)), levels = "all samples"))
  }
  g     <- do.call(paste, c(unname(as.list(d[group_by])), sep = "_"))
  first <- !duplicated(g)
  ord   <- do.call(order, unname(as.list(d[first, group_by, drop = FALSE])))
  factor(g, levels = g[first][ord])
}
