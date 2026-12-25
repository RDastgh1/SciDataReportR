#' Create a codebook from a data frame
#'
#' Create one row per variable. Use `CSVFileName` to save the codebook as
#' a CSV or Excel file.
#'
#' @details
#' Check `Type` before running [RevalueData()]. With `GuessCategorical = TRUE`,
#' variables with five or fewer distinct values may be classified as categorical.
#' Check numeric codes, ordinal scales and continuous measures with few observations.
#' For labelled data, the codebook uses the stored codes and labels, including
#' response options that no one selected. Check the mapping before using it.
#'
#' Use `Label` for tables and plot axes and `Category` to group related variables.
#' Enter missing-value codes in `MissingCode`. To recode a variable, set
#' `Recode` to `yes` and enter the mapping in `Code` (e.g., `0 = No; 1 = Yes`).
#'
#' @seealso [RevalueData()] to apply an edited template, [Codebook_Update()]
#'   to add rows for new variables without losing existing edits, and
#'   [Codebook_FormattedDictionary()] to render the finished codebook.
#'
#' @param data A data frame containing the variables to be summarized.
#' @param CSVFileName A string specifying the output path. Filenames ending in
#'   `.xlsx` (case-insensitive) are saved as Excel workbooks using the optional
#'   `openxlsx` package; other filenames are saved as CSV. If NULL (the default),
#'   no file is created.
#' @param GuessCategorical A logical variable specifying if the function should guess what variables are categorical based on having <= 5 unique values
#'
#' @return A data frame with the following columns:
#' \describe{
#'   \item{Variable}{The names of the variables in the input data frame.}
#'   \item{Label}{The labels of the variables, if available; otherwise, the variable names.}
#'   \item{Type}{The data types of the variables, converted to more user-friendly descriptions.}
#'   \item{Category}{A placeholder column for categorizing variables (default is NA).}
#'   \item{Recode}{1 for variables with value labels. Otherwise NA.}
#'   \item{Code}{The stored codes and their labels, if available.}
#'   \item{Notes}{A placeholder column for any additional notes (default is an empty string).}
#'   \item{Exclude}{A placeholder column for exclusion flags (default is NA).}
#'   \item{MissingCode}{Missing values to recode, initially blank.}
#' }
#'
#' @examples
#' \donttest{
#' # A raw extract: cryptic names, a 0/1 diagnosis, 999 for missing
#' df_Raw <- data.frame(
#'   subj_id = 1:6,
#'   age_yrs = c(58, 61, 999, 47, 72, 66),
#'   sex_cd = c(0, 1, 1, 0, 1, 0),
#'   dx_grp = c(0, 1, 1, 0, 1, 1),
#'   bmi = c(29, 24, 21, 30, 18, 26),
#'   visit_dt = as.Date(c(
#'     "2024-01-05", "2024-01-11", "2024-02-02",
#'     "2024-02-14", "2024-03-01", "2024-03-19"
#'   ))
#' )
#'
#' # Generate and inspect the template before editing it.
#' VarTypes <- Codebook_CreateTemplate(df_Raw)
#'
#' FreezeTableHeader(VarTypes, full_width = TRUE)
#'
#' # Write it out for a collaborator to edit in a spreadsheet
#' path_Template <- file.path(tempdir(), "variable_types.csv")
#' Codebook_CreateTemplate(df_Raw, path_Template)
#'
#' # Use an .xlsx filename to save an Excel workbook instead
#' fn_TemplateExcel <- file.path(tempdir(), "variable_types.xlsx")
#' if (requireNamespace("openxlsx", quietly = TRUE)) {
#'   Codebook_CreateTemplate(df_Raw, fn_TemplateExcel)
#' }
#'
#' # The edits they would make, done here in code
#' VarTypes$Label <- c(
#'   "Participant ID", "Age at visit (years)", "Sex",
#'   "Diagnostic group", "Body mass index (kg/m^2)", "Visit date"
#' )
#' VarTypes$Recode <- c(NA, NA, "yes", "yes", NA, NA)
#' VarTypes$Code <- c(
#'   NA, NA, "0 = Female; 1 = Male", "0 = Control; 1 = Case", NA, NA
#' )
#' VarTypes$MissingCode <- c(NA, "999", NA, NA, NA, NA)
#' VarTypes$Category <- c(
#'   "Identifier", "Demographics", "Demographics",
#'   "Clinical", "Anthropometry", "Design"
#' )
#'
#' # The edits take effect here
#' revalued <- RevalueData(df_Raw, VarTypes)
#' df_Labelled <- revalued$RevaluedData
#'
#' FreezeTableHeader(df_Labelled, full_width = TRUE)
#'
#' # The Category column now defines variable sets
#' vars_Demographics <- VarTypes$Variable[VarTypes$Category == "Demographics"]
#' vars_Demographics
#' }
#'
#' @importFrom sjlabelled get_label
#' @importFrom utils write.csv
#' @param DataFrame \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @export
Codebook_CreateTemplate <- function(data,
    CSVFileName = NULL,
    GuessCategorical = TRUE,
    DataFrame = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "Codebook_CreateTemplate(DataFrame)", "Codebook_CreateTemplate(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data


  # A column can have several classes but needs only one codebook row.
  Types <- vapply(DataFrame, function(x) {
    if (inherits(x, "Date")) return("Date")
    if (is.ordered(x)) return("Ordinal")
    if (is.factor(x) || is.logical(x)) return("Categorical")
    if (isTRUE(GuessCategorical) && length(unique(x)) <= 5L) return("Categorical")
    if (is.numeric(x)) return("Double")
    if (is.character(x)) return("String")
    NA_character_
  }, character(1))
  Types <- factor(Types, levels = c("Double", "Categorical", "String", "Date", "Ordinal"))

  # Get variable labels (if available)
  DataLabels <- sjlabelled::get_label(DataFrame, def.value = colnames(DataFrame))

  # Create the template dataframe
  VariableTypes <- data.frame(Variable = colnames(DataFrame),
                              Label = DataLabels, Type = Types, Category = NA, Recode = NA,
                              Code = NA, Notes = "", Exclude = NA, MissingCode = "")

  # Handle labelled factors (e.g., variables loaded from SPSS using `haven`)
  for (i in seq_along(DataFrame)) {
    # Observed levels can omit a response or be in a different order.
    codes <- attr(DataFrame[[i]], "labels", exact = TRUE)
    if (!length(codes) || is.null(names(codes))) next
    VariableTypes$Recode[i] <- 1
    VariableTypes$Code[i] <- paste(codes, names(codes), sep = "=", collapse = "; ")
  }

  # Optionally save the output as Excel or CSV based on the filename
  if (!is.null(CSVFileName)) {
    if (tolower(tools::file_ext(CSVFileName)) == "xlsx") {
      if (!requireNamespace("openxlsx", quietly = TRUE)) {
        stop("Package `openxlsx` is required to save an Excel workbook. Install it with install.packages('openxlsx').", call. = FALSE)
      }
      openxlsx::write.xlsx(VariableTypes, CSVFileName, rowNames = FALSE)
    } else {
      write.csv(VariableTypes, CSVFileName, row.names = FALSE)
    }
  }

  return(VariableTypes)
}
