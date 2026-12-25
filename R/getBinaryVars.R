#' @rdname VariableSelection
#' @order 3
#' @export
GetBinaryVars <- function(data,
    Ordinal = TRUE,
    Revalued = TRUE,
    DataFrame = lifecycle::deprecated(),
    count_missing = FALSE) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "GetBinaryVars(DataFrame)", "GetBinaryVars(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data

  if (!is.logical(count_missing) || length(count_missing) != 1L || is.na(count_missing)) {
    stop("count_missing must be TRUE or FALSE.")
  }
  if (Revalued) {
    # For revalued data, focus on factors with exactly 2 levels
    if (Ordinal) {
      # Include all factors (ordered and unordered)
      CatVars <- DataFrame %>%
        dplyr::select(dplyr::where(is.factor)) %>%
        names()
    } else {
      # Exclude ordered factors
      CatVars <- DataFrame %>%
        dplyr::select(dplyr::where(is.factor) & !dplyr::where(is.ordered)) %>%
        names()
    }

    # Select binary variables from categorical variables (2 levels)
    BinaryVars <- DataFrame %>%
      dplyr::select(dplyr::all_of(CatVars)) %>%
      dplyr::select(dplyr::where(~ length(levels(.)) == 2)) %>%
      names()
  } else {
    # For non-revalued data, check for variables with 2 unique values
    BinaryVars <- DataFrame %>%
      dplyr::select(dplyr::where(~ dplyr::n_distinct(., na.rm = !count_missing) == 2)) %>%
      names()
  }

  # Return the names of binary variables
  return(BinaryVars)
}
