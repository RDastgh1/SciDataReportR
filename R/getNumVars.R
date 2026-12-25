#' Select numeric, categorical and binary variables
#'
#' @name VariableSelection
#' @description
#' Use these functions after [RevalueData()] to select variables by their
#' class in the recoded data.
#'
#' @param data Data frame to check.
#' @param Ordinal Include ordered factors. Defaults to `FALSE` for `GetNumVars()`
#'   and `TRUE` for `GetCatVars()` and `GetBinaryVars()`.
#' @param Revalued With `TRUE`, `GetBinaryVars()` selects factors with two levels,
#'   including unused levels. With `FALSE`, it checks all columns for exactly
#'   two distinct observed values and ignores `Ordinal`.
#' @param count_missing For raw data only. Set `TRUE` to count missingness
#'   as a separate value as in earlier versions. By default 0, 1 and NA are
#'   binary, whereas 1, 1 and NA are constant.
#' @param DataFrame Deprecated. Use `data`.
#' @return A character vector of column names in data order.
#' @details
#' `GetNumVars()` selects numeric columns, including numeric IDs and 0/1 codes.
#' `GetCatVars()` selects factors. A two-level factor can appear in both the
#' categorical and binary lists. Setting `Ordinal = TRUE` includes ordered
#' factors without converting them to numbers.
#' @seealso [CreateBinaryMapping()] to check the positive level for each variable.
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' vars_Numeric <- GetNumVars(df_All)
#' vars_Categorical <- GetCatVars(df_All)
#' vars_Binary <- GetBinaryVars(df_All)
#' head(vars_Numeric)
#' vars_Categorical
#' vars_Binary
#'
#' # Exclude ordered factors from the categorical variables.
#' GetCatVars(df_All, Ordinal = FALSE)
#' @rdname VariableSelection
#' @order 1
#' @importFrom dplyr select where
#' @export
GetNumVars <- function(data,
    Ordinal = FALSE,
    DataFrame = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "GetNumVars(DataFrame)", "GetNumVars(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data

  NumVars <- DataFrame %>% dplyr::select(dplyr::where(is.numeric)) %>% names()
  if (Ordinal) {
    NumVars <- DataFrame %>% dplyr::select(dplyr::where(is.numeric) | dplyr::where(is.ordered)) %>% names()
  }
  return(NumVars)
}
