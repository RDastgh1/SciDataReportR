#' Edit variable lists and reverse factor levels
#'
#' @name GeneralUtilities
#' @description
#' Use `InsertValues()` and `RemoveString()` to edit a vector of variable
#' names. Use `ReverseFactorLevels()` to change the order of factor levels
#' in a data frame.
#'
#' @param vec Character vector to update.
#' @param values Values to insert, in the order supplied.
#' @param after_value A single nonmissing value in `vec`. If repeated, the
#'   first match is used. A missing match raises an error.
#' @param location Insert `"before"` or `"after"` the match.
#' @param Orig Original character vector.
#' @param Remove Values to remove. Absent values are ignored.
#' @param data Data frame containing the factors.
#' @param variables Names of factor columns to reverse.
#' @param df Deprecated. Use `data`.
#' @return `InsertValues()` and `RemoveString()` return a vector. Removing
#'   entries preserves the order and duplicates of the remaining values.
#'   `ReverseFactorLevels()` returns a data frame with the selected factor levels
#'   reversed and the variable labels retained.
#' @seealso [GetNumVars()] and [GetCatVars()] to select variables by type.
#' @examples
#' vars_Table <- c("age", "Diagnosis", "AXL")
#' vars_Table <- InsertValues(vars_Table, "sex", after_value = "age")
#' RemoveString(vars_Table, "Diagnosis")
#'
#' df_Data <- data.frame(group = factor(c("A", "B", "A")))
#' df_Reversed <- ReverseFactorLevels(df_Data, "group")
#' levels(df_Reversed$group)
#' @rdname GeneralUtilities
#' @order 1
#' @export
InsertValues <- function(vec, values, after_value, location = "after") {
  location <- match.arg(location, c("after", "before"))
  if (length(after_value) != 1L || is.na(after_value)) {
    stop("after_value must be one nonmissing value.")
  }
  index <- match(after_value, vec)
  if (is.na(index)) stop(after_value, " not found in the vector")
  if (location == "before") index <- index - 1L
  append(vec, values, after = index)
}
