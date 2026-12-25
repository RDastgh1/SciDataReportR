#' Check which values are absent from a vector
#'
#' @description Return `TRUE` for each value in the first vector that is absent from the
#' second. Use this to identify variables missing from a codebook.
#'
#' @name not_in_operator
#' @seealso [VariableSelection()],
#'   [Codebook_Update()]
#' @param x Values to check.
#' @param y Reference values.
#' @return A logical vector with one entry per value in `x`.
#' @examples
#' c("age", "score") %notin% c("age", "sex")
#' @export
`%notin%` <- function(x, y) {
  !(x %in% y)
}

#' @noRd
#' @export
`%!in%` <- function(x, y) {
  lifecycle::deprecate_soft("22.0.0", "`%!in%`()", "`%notin%`()")
  x %notin% y
}
