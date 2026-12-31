#' Suggest read lengths for the analysis
#'
#' Looks at how common each read length is (average over the samples, every sample counts
#' equally) and suggests the most common ones. Give either `cutoff` or `n`; the function
#' picks the method from the argument you use. Without both, `cutoff = 0.9` is used.
#' The suggestion says nothing about the quality of the reads.
#'
#' @param qc Data frame from readlength_distribution()
#' @param cutoff Share of the reads to cover, between 0 and 1 (e.g. 0.9). The most common
#'   read lengths are taken until together they reach this share.
#' @param n Number of read lengths (e.g. 5). The `n` most common read lengths are taken.
#' @param contiguous If TRUE, fill gaps so the result is one continuous range (e.g. 27:31)
#' @return Integer vector of suggested read lengths
#' @examples
#' \dontrun{
#' suggest_readlengths(qc)               # cutoff = 0.9, the default
#' suggest_readlengths(qc, cutoff = 0.95)
#' suggest_readlengths(qc, n = 5)
#' }
#' @export
suggest_readlengths <- function(qc, cutoff = NULL, n = NULL, contiguous = TRUE) {

  check_columns(qc, c("sample_name", "readlength", "pct"), "qc", "readlength_distribution")

  # which method? decided by the argument the user gave
  if (!is.null(cutoff) && !is.null(n)) {
    stop("Please give either 'cutoff' (share of reads to cover) or 'n' (number of read lengths), not both.",
         call. = FALSE)
  }
  if (is.null(cutoff) && is.null(n)) cutoff <- 0.9

  if (!is.null(cutoff)) {
    if (!is.numeric(cutoff) || length(cutoff) != 1 || cutoff <= 0 || cutoff > 1) {
      stop("'cutoff' is a share between 0 and 1, for example 0.9 for 90% of the reads.", call. = FALSE)
    }
  } else {
    if (!is.numeric(n) || length(n) != 1 || n < 1) {
      stop("'n' has to be a single number >= 1, for example 5.", call. = FALSE)
    }
  }

  n_samples <- length(unique(qc$sample_name))

  # average % of reads per read length; every sample counts equally
  avg <- tapply(qc$pct, qc$readlength, sum) / n_samples
  avg <- stats::setNames(as.numeric(avg), names(avg))
  avg <- sort(avg, decreasing = TRUE)

  if (!is.null(n)) {
    chosen <- as.integer(names(avg)[seq_len(min(n, length(avg)))])
    rule   <- paste("the", n, "most common read lengths")
  } else {
    # take the most common lengths until together they reach the cutoff
    n_needed <- which(cumsum(avg) >= cutoff * 100 - 1e-8)[1]
    if (is.na(n_needed)) n_needed <- length(avg)
    chosen <- as.integer(names(avg)[seq_len(n_needed)])
    rule   <- paste0("most common read lengths up to ", cutoff * 100, "% of the reads")
  }

  # fill gaps so the result is one continuous range
  if (contiguous) chosen <- seq(min(chosen), max(chosen))
  chosen <- sort(chosen)

  # how much of each sample's reads do the chosen lengths cover?
  in_range <- qc$readlength %in% chosen
  covered  <- tapply(qc$pct[in_range], qc$sample_name[in_range], sum)

  say("Rule:", rule, "\n")
  if (contiguous) {
    say("Suggested read lengths:", min(chosen), "-", max(chosen), "nt\n")
  } else {
    say("Suggested read lengths:", paste(chosen, collapse = ", "), "nt\n")
  }
  say("They cover on average", round(mean(covered), 1), "% of the reads (lowest sample:",
      round(min(covered), 1), "%)\n")

  chosen
}
