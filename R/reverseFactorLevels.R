#' @rdname GeneralUtilities
#' @order 3
#' @export
ReverseFactorLevels <- function(data,
    variables,
    df = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(df)) {
    lifecycle::deprecate_warn("19.15.0", "ReverseFactorLevels(df)", "ReverseFactorLevels(data)")
    data <- df
  }
  if (!missing(data)) df <- data

  # Check if all specified variables are in the dataframe
  missing_vars <- setdiff(variables, colnames(df))
  if (length(missing_vars) > 0) {
    stop("The following variables are not in the dataframe: ", paste(missing_vars, collapse = ", "))
  }

  # Check if all specified variables are factors
  non_factors <- variables[!sapply(df[variables], is.factor)]
  if (length(non_factors) > 0) {
    stop("The following variables are not factors: ", paste(non_factors, collapse = ", "))
  }

  # Reverse levels of specified variables, retaining labels
  df[variables] <- lapply(variables, function(var_name) {
    var <- df[[var_name]]

    # Get the label if it exists
    var_label <- attr(var, "label")

    # Reverse the factor levels
    reversed_var <- factor(var, levels = rev(levels(var)))

    # Reassign the label
    if (!is.null(var_label)) {
      attr(reversed_var, "label") <- var_label
    }

    return(reversed_var)
  })

  return(df)
}
