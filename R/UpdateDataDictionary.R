#' Update an existing data dictionary with new variables and types
#'
#' Update an existing data dictionary with new variables and their corresponding types.
#'
#' @param OldDataDictionary The existing data dictionary to be updated.
#' @param NewDataFrame The new data frame containing additional variables.
#'
#' @return A list containing the new variables and the updated data dictionary.
#'
#' @examples
#' df_Data <- data.frame(age = c(50, 67), score = c(9, 12))
#' df_Dictionary <- data.frame(Variable = "age", Label = "Age (years)")
#' updated <- UpdateDataDictionary(df_Dictionary, df_Data)
#' updated$NewAdditions

#' @noRd
UpdateDataDictionary <- function(OldDataDictionary, NewDataFrame) {

  # Preserve the original return names and type codes for older analyses.
  vars_New <- setdiff(names(NewDataFrame), OldDataDictionary$Variable)
  types <- vapply(vars_New, function(variable) {
    x <- NewDataFrame[[variable]]
    if (is.numeric(x)) return("Double")
    if (is.character(x) || is.factor(x)) return("Categorical")
    NA_character_
  }, character(1), USE.NAMES = FALSE)
  df_New <- data.frame(Variable = vars_New, Label = vars_New, Type = types,
                       Category = rep(NA, length(vars_New)), Recode = rep(NA, length(vars_New)))
  df_Updated <- OldDataDictionary
  if (length(vars_New)) df_Updated <- dplyr::bind_rows(df_Updated, df_New)
  list(NewAdditions = df_New, NewDataDictionary = df_Updated)
}
