# internal: checks that `annot` is the list from prepare_annotation() and has the elements
# that the calling function needs (e.g. "exons_tx", "tx_info")
check_annot <- function(annot, needs) {
  if (!is.list(annot) || is.data.frame(annot) || !all(needs %in% names(annot))) {
    stop("'annot' has to be the whole list from prepare_annotation() (not annot$tx_info or ",
         "annot$exons_tx) with the element(s): ", paste(needs, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}
