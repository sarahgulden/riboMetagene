# the lines of everything an expression says as messages
msg_lines <- function(expr) unlist(strsplit(testthat::capture_messages(expr), "\n"))

# like expect_output(), but for messages:
#   expect_says(f(), "text")  the messages match "text"
#   expect_says(f())          the function says something
#   expect_says(f(), NA)      the function says nothing
expect_says <- function(expr, regexp = NULL) {
  out <- msg_lines(expr)
  if (identical(regexp, NA)) return(testthat::expect_length(out, 0))
  testthat::expect_true(length(out) > 0 && (is.null(regexp) || any(grepl(regexp, out))))
}
