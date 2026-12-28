#' Example Dataset: SampleVariableTypes
#'
#' An example of a modified VariableTypes file to be used to Revalue SampleData.
#'
#' @format A data frame with 12 columns and 138 rows:
#' \describe{
#'   \item{Variable}{Variable name, as listed in column name of data file.}
#'   \item{Label}{Variable label, as desired in tables and figures.}
#'   \item{Type}{How the variable should be treated, e.g., continuous (double) or categorical.}
#'   \item{Category}{Research category for selecting variables. Age and sex belong to Demographics. Biomarkers belong to Lab Measures.}
#'   \item{Recode}{0 or 1, indicating whether or not this variable should be recoded.}
#'   \item{Code}{If the variable should be recoded, how it should be recoded.}
#'   \item{Notes}{Optional notes for the variable.}
#'   \item{Exclude}{Optional for filtering: whether or not this variable should be excluded.}
#'   \item{Subcategory}{Optional additional categories for the variable.}
#'   \item{Include}{Optional for filtering: whether or not this variable should be included.}
#'   \item{MissingCode}{Optional: if a value should be considered NA.}
#'   \item{MarkerGroup}{Broad group for coloring biomarker plots. Missing for non-lab variables.}
#' }
#' @details
#' Use [RevalueData()] to apply the labels, variable types, recoding rules
#' and missing-value codes to [SampleData]. Use `Category`, `Subcategory`
#' and `Include` to select variables for analysis.
#' The PCA example uses `MarkerGroup` to keep the legend short. The
#' 19 lab subcategories map to seven groups before fitting the PCA. For
#' example, receptors and adhesion molecules share a color, but you can
#' still select just the receptors using `Subcategory`.
#'
#' @seealso [SampleData] for the data it describes,
#'   [Codebook_CreateTemplate()] to generate one for your own data, and
#'   [RevalueData()] to apply it.
#'
#' @source Exported from CreateVariableTypes(SampleData, "SampleData.csv") and modified in Excel.
#' @examples
#' data(SampleVariableTypes)
#'
#' dim(SampleVariableTypes)
#' table(SampleVariableTypes$Type)
#' table(SampleVariableTypes$MarkerGroup)
#'
#' \donttest{
#' # Check which codebook entries are in SampleData.
#' FreezeTableHeader(
#'   SampleVariableTypes,
#'   height = "420px", full_width = TRUE
#' )
#'
#' # Only the rows carrying an instruction
#' rows_WithRules <- !is.na(SampleVariableTypes$Code) |
#'   (!is.na(SampleVariableTypes$MissingCode) & SampleVariableTypes$MissingCode != "")
#'
#' FreezeTableHeader(
#'   SampleVariableTypes[
#'     rows_WithRules,
#'     c("Variable", "Label", "Type", "Recode", "Code", "MissingCode")
#'   ],
#'   full_width = TRUE
#' )
#'
#' # The grouping columns define variable sets
#' vars_Labs <- SampleVariableTypes$Variable[
#'   !is.na(SampleVariableTypes$Category) &
#'     SampleVariableTypes$Category == "Lab Measures"
#' ]
#' length(vars_Labs)
#' utils::head(vars_Labs)
#' }
"SampleVariableTypes"
