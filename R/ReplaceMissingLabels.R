#' Fill in missing variable labels
#'
#' Use the column name when a variable label is missing, empty or contains
#' only spaces. Existing labels are retained.
#'
#' @param data A data frame.
#' @return The data frame with variable labels added where needed.
#' @importFrom sjlabelled get_label set_label
#' @importFrom labelled var_label
#' @examples
#' df_Visits <- data.frame(age = c(52, 61, 77), bmi = c(24, 30, 22), smoker = c(0, 1, 0))
#' labelled::var_label(df_Visits$age) <- "Age (years)"
#' labelled::var_label(df_Visits$bmi) <- ""
#'
#' df_Labelled <- ReplaceMissingLabels(df_Visits)
#' labelled::var_label(df_Labelled)
#'
#' @param df \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @export
#' @seealso [RevalueData()]

ReplaceMissingLabels <- function(data,
    df = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(df)) {
    lifecycle::deprecate_warn("19.15.0", "ReplaceMissingLabels(df)", "ReplaceMissingLabels(data)")
    data <- df
  }
  if (!missing(data)) df <- data

  for (i in seq_along(df)) {
    label <- attr(df[[i]], "label", exact = TRUE)
    if (!length(label) || all(is.na(label) | !nzchar(trimws(label)))) {
      labelled::var_label(df[[i]]) <- names(df)[i]
    }
  }
  return(df)
}
