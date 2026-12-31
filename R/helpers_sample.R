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

# Checks that every sample in 'needed' is in the sample table exactly once
# @noRd
check_samples <- function(samples, needed) {
  if (is.null(samples)) return(invisible(TRUE))
  if (!"sample_name" %in% colnames(samples)) {
    stop("'samples' needs the column 'sample_name'.", call. = FALSE)
  }
  absent <- setdiff(needed, samples$sample_name)
  if (length(absent) > 0) {
    stop("These samples are missing in 'samples': ", paste(absent, collapse = ", "), call. = FALSE)
  }
  twice <- intersect(needed, samples$sample_name[duplicated(samples$sample_name)])
  if (length(twice) > 0) {
    stop("These samples are in 'samples' more than once: ", paste(twice, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

# Adds the experiment columns of 'samples' (tissue, months, ...) to a result; keeps the row order
# @noRd
add_sample_columns <- function(df, samples) {
  if (is.null(samples)) return(df)
  check_samples(samples, unique(df$sample_name))
  samples <- as.data.frame(samples)
  extra <- setdiff(colnames(samples), c("sample_name", "filepath", "filename"))
  clash <- intersect(extra, colnames(df))
  if (length(clash) > 0) {
    stop("Please rename these columns of 'samples', the result already uses the names: ",
         paste(clash, collapse = ", "), call. = FALSE)
  }
  df[extra] <- samples[match(df$sample_name, samples$sample_name), extra, drop = FALSE]
  df
}

# Like add_sample_columns(), for a result with Ribo-seq and RNA-seq rows (column 'assay'): every
# RNA-seq sample gets the experiment columns of its Ribo-seq partner (samples[[pair_col]])
# @noRd
add_pair_columns <- function(df, samples, pair_col = "rna_sample") {
  if (is.null(samples)) return(df)
  check_samples(samples, character(0))                       # only: is there a column sample_name?
  is_rna <- df$assay == "RNA"
  if (any(is_rna) && !pair_col %in% colnames(samples)) {
    stop("'samples' needs the column '", pair_col, "' with the name of the paired RNA-seq sample.",
         call. = FALSE)
  }

  # the Ribo-seq sample that every row belongs to (for a Ribo-seq row: the sample itself)
  own  <- as.character(df$sample_name)
  ribo <- own
  ribo[is_rna] <- as.character(samples$sample_name)[match(own[is_rna], samples[[pair_col]])]
  if (anyNA(ribo)) {
    stop("These RNA-seq samples are missing in samples$", pair_col, ": ",
         paste(unique(own[is.na(ribo)]), collapse = ", "), call. = FALSE)
  }

  # look up the columns with the Ribo-seq name, then put the own name back
  df$sample_name <- ribo
  df <- add_sample_columns(df, samples[, setdiff(colnames(samples), pair_col), drop = FALSE])
  df$sample_name <- own
  df
}
