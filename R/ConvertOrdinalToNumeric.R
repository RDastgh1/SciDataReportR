#' Prepare ordinal variables for analysis
#'
#' Use ordered factors as categories or score them by level. For example, low,
#' moderate and high are scored 1, 2 and 3 even if the original codes in
#' [RevalueData()] were 0, 2 and 10. Missing observations stay missing.
#'
#' @section Handling ordinal variables:
#' The order of the factor levels determines the ranks. For example, if
#' severity is recorded as None, Mild, Moderate and Severe, the ranks are
#' 1, 2, 3 and 4. Severe is still 4 if no one reports moderate symptoms.
#' Use [RevalueData()] first if your data contain numeric codes.
#'
#' \describe{
#'   \item{`"Continuous"`}{Replace the ordered factor with its ranks.}
#'   \item{`"Categorical"`}{Keep the ordered factor.}
#'   \item{`"Both"`}{Keep the original column and add a categorical and a
#'     numeric version. Use `variable_map` to find their names.}
#'   \item{`"Exclude"`}{Remove the variable from the analysis list. The
#'     original column stays in the data frame. Use `ReturnMetadata = TRUE`
#'     and select the columns in `variables` to see the effect.}
#' }
#'
#' Using ranks as a linear predictor assumes the same change in the outcome
#' for each increase of one level. Use categories if the change from mild to
#' moderate symptoms may differ from the change from moderate to severe.
#'
#' @param data The data frame containing the variables.
#' @param variables Character vector of variables to consider. If `NULL`, all
#'   columns are considered.
#' @param TreatOrdinalAs How ordinal variables are handled: `"Continuous"`,
#'   `"Categorical"`, `"Both"`, or `"Exclude"`.
#' @param Relabel Logical; when `TreatOrdinalAs = "Both"`, apply descriptive
#'   labels to the derived categorical and continuous variables.
#' @param ReturnMetadata Logical; if `FALSE` (default), return only the
#'   transformed data frame. If `TRUE`, return a list containing the data,
#'   selected variables, ordinal variables, variable map, and treatment.
#'
#' @return A transformed data frame, or a metadata list when
#'   `ReturnMetadata = TRUE`.
#'
#' @examples
#' df_Visits <- data.frame(
#'   age = c(52, 61, 77, 48),
#'   severity = ordered(c("None", "Mild", "Severe", NA),
#'     levels = c("None", "Mild", "Moderate", "Severe"))
#' )
#' ConvertOrdinalToNumeric(df_Visits)
#'
#' both <- ConvertOrdinalToNumeric(df_Visits, TreatOrdinalAs = "Both",
#'   ReturnMetadata = TRUE)
#' both$data[both$variable_map$severity]
#'
#' selected <- ConvertOrdinalToNumeric(df_Visits, TreatOrdinalAs = "Exclude",
#'   ReturnMetadata = TRUE)
#' selected$data[selected$variables]
#'
#' @importFrom sjlabelled get_label set_label
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Variables \strong{Deprecated} (since 19.15.0). Use \code{variables} instead.
#' @export
#' @seealso [RevalueData()],
#'   [CreateBinaryMapping()]
ConvertOrdinalToNumeric <- function(data,
    variables = NULL,
    TreatOrdinalAs = c("Continuous", "Categorical", "Both", "Exclude"),
    Relabel = TRUE,
    ReturnMetadata = FALSE,
    Data = lifecycle::deprecated(),
    Variables = lifecycle::deprecated()) {
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "ConvertOrdinalToNumeric(Data)", "ConvertOrdinalToNumeric(data)")
    data <- Data
  }
  if (lifecycle::is_present(Variables)) {
    lifecycle::deprecate_warn("19.15.0", "ConvertOrdinalToNumeric(Variables)", "ConvertOrdinalToNumeric(variables)")
    variables <- Variables
  }

  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }
  if (is.null(variables)) variables <- names(data)
  if (!is.character(variables)) {
    stop("`variables` must be a character vector or NULL.", call. = FALSE)
  }
  missing_vars <- setdiff(variables, names(data))
  if (length(missing_vars)) {
    stop("Variables not found in data: ", paste(missing_vars, collapse = ", "), call. = FALSE)
  }
  if (!is.logical(Relabel) || length(Relabel) != 1 || is.na(Relabel)) {
    stop("`Relabel` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(ReturnMetadata) || length(ReturnMetadata) != 1 || is.na(ReturnMetadata)) {
    stop("`ReturnMetadata` must be TRUE or FALSE.", call. = FALSE)
  }
  TreatOrdinalAs <- match.arg(TreatOrdinalAs)

  maps <- .OrdinalMaps(data, variables)
  ordinal_variables <- variables[vapply(data[variables], .IsOrdinal, logical(1))]
  output_variables <- variables
  variable_map <- stats::setNames(as.list(variables), variables)

  if (TreatOrdinalAs == "Continuous") {
    data <- .ApplyOrdinalMaps(data, maps)
  } else if (TreatOrdinalAs == "Exclude") {
    output_variables <- setdiff(variables, ordinal_variables)
    variable_map[ordinal_variables] <- rep(list(character(0)), length(ordinal_variables))
  } else if (TreatOrdinalAs == "Both" && length(ordinal_variables)) {
    display_labels <- ScidrDisplayLabels(data, ordinal_variables, Relabel)
    output_variables <- character(0)
    variable_map <- list()
    for (var in variables) {
      if (!var %in% ordinal_variables) {
        output_variables <- c(output_variables, var)
        variable_map[[var]] <- var
        next
      }
      categorical_var <- paste0(".scidr_ordinal_categorical_", var)
      continuous_var <- paste0(".scidr_ordinal_continuous_", var)
      if (any(c(categorical_var, continuous_var) %in% names(data)))
        stop("Ordinal output column already exists for ", var, ".", call. = FALSE)
      data[[categorical_var]] <- sjlabelled::set_label(
        data[[var]], paste0(display_labels[[var]], " (categorical)")
      )
      data[[continuous_var]] <- sjlabelled::set_label(
        .ApplyOrdinalMaps(data[var], maps)[[var]], paste0(display_labels[[var]], " (continuous)")
      )
      output_variables <- c(output_variables, categorical_var, continuous_var)
      variable_map[[var]] <- c(categorical_var, continuous_var)
    }
  }

  if (!ReturnMetadata) return(data)
  list(
    data = data,
    variables = output_variables,
    ordinal_variables = ordinal_variables,
    variable_map = variable_map,
    treatment = TreatOrdinalAs
  )
}
