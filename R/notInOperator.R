#' Check which values are absent from a vector
#'
#' @description Return `TRUE` for each value in the first vector that is absent from the
#' second. Use this to identify variables missing from a codebook.
#'
#' @details `%notin%` and `%!in%` are equivalent spellings.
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

#' @rdname not_in_operator
#' @export
`%!in%` <- `%notin%`
