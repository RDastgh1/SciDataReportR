#' Prepare numeric data safely for analysis
#'
#' Safely coerces selected variables in a data frame to numeric format while
#' preserving column names and replacing non-finite values (`Inf`, `-Inf`,
#' `NaN`) with `NA`.
#'
#' Character and factor variables are converted using
#' `as.numeric(as.character(x))` to avoid incorrect factor level coercion.
#'
#' @param data A data frame.
#' @param variables Character vector of variable names to process.
#'   Defaults to all columns.
#'
#' @return A data frame with selected variables converted to numeric and
#'   non-finite values replaced with `NA`.
#'
#' @examples
#' df <- data.frame(
#'   x = c("1", "2", "3"),
#'   y = c(1, 2, Inf),
#'   z = factor(c("4", "5", "6"))
#' )
#'
#' PrepNumericData(df)
#'
#' @param df \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @noRd
PrepNumericData <- function(data,
    variables = names(data),
    df = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(df)) {
    lifecycle::deprecate_warn("19.15.0", "PrepNumericData(df)", "PrepNumericData(data)")
    data <- df
  }
  if (!missing(data)) df <- data


  if (!is.data.frame(df)) stop("data must be a data frame.")
  if (!is.character(variables) || !length(variables) || anyNA(variables)) {
    stop("variables must contain column names.")
  }
  vars_Missing <- setdiff(variables, names(df))
  if (length(vars_Missing)) {
    stop("Unknown columns: ", paste(vars_Missing, collapse = ", "), call. = FALSE)
  }

  df_Numeric <- as.data.frame(df[, unique(variables), drop = FALSE], check.names = FALSE)
  for (variable in names(df_Numeric)) {
    x <- df_Numeric[[variable]]
    if (!is.numeric(x)) {
      converted <- suppressWarnings(as.numeric(as.character(x)))
      invalid <- !is.na(x) & is.na(converted) & !is.nan(converted)
      if (any(invalid)) {
        stop("Cannot convert ", sum(invalid), " value(s) in '", variable,
             "' to numeric. Check the coding before analysis.", call. = FALSE)
      }
      x <- converted
    }
    x[!is.finite(x)] <- NA_real_
    df_Numeric[[variable]] <- x
  }
  df_Numeric
}
