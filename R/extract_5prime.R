#' Extract 5' end count tables for several BAM files
#'
#' @param samples Data frame from list_bam_samples() (needs filepath and sample_name)
#' @param unique_only Passed on to bam_to_5prime_counts()
#' @param out_dir Optional folder. If given, every table is saved there as <sample_name>.rds,
#'   and samples that already have a file are loaded instead of re-reading the BAM. The function
#'   stops if a saved table was made with another setting of unique_only
#' @return A named list with one count table per sample (named by sample_name)
#' @export
extract_5prime <- function(samples, unique_only = FALSE, out_dir = NULL) {

  if (!is.null(out_dir)) dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  result <- list()

  for (i in seq_len(nrow(samples))) {

    name <- samples$sample_name[i]
    say("=== Sample", i, "of", nrow(samples), ":", name, "===\n")

    rds_file <- if (!is.null(out_dir)) file.path(out_dir, paste0(name, ".rds")) else NULL

    # already done in an earlier run? then just load it
    if (!is.null(rds_file) && file.exists(rds_file)) {
      result[[name]] <- load_saved_table(rds_file, unique_only)
      next
    }

    # read the BAM; if it is broken (e.g. a truncated download), report it and carry on
    tab <- tryCatch(
      bam_to_5prime_counts(samples$filepath[i], unique_only = unique_only),
      error = function(e) {
        say("FAILED:", conditionMessage(e), "\n")
        NULL
      }
    )
    if (is.null(tab)) next
    attr(tab, "unique_only") <- unique_only      # checked when the saved table is loaded again

    if (!is.null(rds_file)) saveRDS(tab, rds_file)
    result[[name]] <- tab
  }

  say("Done:", length(result), "of", nrow(samples), "samples\n")
  result
}

# internal: load a saved table, but only if it was made with the same unique_only
load_saved_table <- function(rds_file, unique_only) {
  tab   <- readRDS(rds_file)
  saved <- attr(tab, "unique_only")              # NULL for files from older versions
  if (!is.null(saved) && saved != unique_only) {
    stop("The saved table ", basename(rds_file), " was made with unique_only = ", saved,
         ". Use the same setting, or another out_dir.", call. = FALSE)
  }
  say("Found a saved table, loading it",
      if (is.null(saved)) "(older file: it is not known if it was made with unique_only)" else "")
  tab
}
