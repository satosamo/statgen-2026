# Rows are proteins, columns are samples. Zero is a valid detection count.
check_counts <- function(y, n, x) {
  whole <- function(z) is.numeric(z) && all(is.finite(z)) && all(z == floor(z))
  stopifnot(
    is.matrix(y), nrow(y) > 0L, whole(y),
    is.null(dim(n)), length(n) == nrow(y), whole(n), all(n >= 1),
    is.null(dim(x)), length(x) == ncol(y), !anyNA(x), length(unique(x)) == 2L,
    all(y >= 0), all(y <= n)
  )
  if (!is.null(names(n))) stopifnot(identical(names(n), rownames(y)))
  if (!is.null(names(x))) stopifnot(identical(names(x), colnames(y)))
  invisible(TRUE)
}
