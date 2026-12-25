#' Create Summary Table using gtsummary
#'
#' Summarize the selected variables with `gtsummary::tbl_summary()`.
#' Use `TreatOrdinalAs` to specify how to summarize ordinal variables.
#'
#' @param data The data frame to create the summary table from.
#' @param variables Optional. A character vector specifying the names of variables to include in the summary table. If NULL, all variables are included.
#' @param TreatOrdinalAs Character. Specifies how ordinal variables should be treated. Can be "Continuous", "Categorical", or "Both".
#' @param Relabel Logical; if TRUE (default), use attached variable labels.
#' @param AutoDetectDistribution Deprecated. This argument has no effect.
#' @param IncludeMissing Character matching gtsummary criteria. Can be "no", "ifany", or "always". Default is "ifany"
#' @return A summary table created using gtsummary.
#' @importFrom gtsummary tbl_summary
#' @importFrom dplyr select all_of
#'
#' @references
#' Sjoberg D, Whiting K, Curry M, Lavery J, Larmarange J (2021).
#' Reproducible Summary Tables with the gtsummary Package. The R Journal,
#' 13(1), 570-580. \doi{10.32614/RJ-2021-053}
#'
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' # Attach labels and factor levels so the table is publication-ready
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' # A Table 1 across 16 mixed-type variables
#' vars <- c(
#'   "Diagnosis", "age", "sex", "Genotype", "AXL", "Adiponectin",
#'   "Alpha_1_Antitrypsin", "Alpha_2_Macroglobulin", "Apolipoprotein_A1",
#'   "Apolipoprotein_B", "C_Reactive_Protein", "Cortisol", "Cystatin_C",
#'   "Ferritin", "Insulin", "Leptin"
#' )
#'
#' MakeTable1(df_All, variables = vars)
#'
#' @param DataFrame \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Variables \strong{Deprecated} (since 19.15.0). Use \code{variables} instead.
#' @export
#' @seealso [CreateStatisticsTable()],
#'   [CreateSummaryTable()],
#'   [MakeComparisonTable()]
MakeTable1 <- function(data,
    variables = NULL,
    TreatOrdinalAs = "Categorical",
    Relabel = TRUE,
    AutoDetectDistribution = lifecycle::deprecated(),
    IncludeMissing = "ifany",
    DataFrame = lifecycle::deprecated(),
    Variables = lifecycle::deprecated()) {
  if (lifecycle::is_present(AutoDetectDistribution)) {
    lifecycle::deprecate_warn("23.0.0", "MakeTable1(AutoDetectDistribution)",
      details = "This argument has no effect.")
  }
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "MakeTable1(DataFrame)", "MakeTable1(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data
  if (lifecycle::is_present(Variables)) {
    lifecycle::deprecate_warn("19.15.0", "MakeTable1(Variables)", "MakeTable1(variables)")
    variables <- Variables
  }
  Variables <- variables

  if (is.null(Variables)) {
    Variables <- colnames(DataFrame)
  }

  ordinal <- ConvertOrdinalToNumeric(
    DataFrame, Variables, TreatOrdinalAs = TreatOrdinalAs,
    Relabel = Relabel, ReturnMetadata = TRUE
  )
  DataFrame <- ScidrApplyDisplayLabels(ordinal$data, ordinal$variables, Relabel)
  Variables <- ordinal$variables

  Table1 <- DataFrame %>%
    dplyr::select(dplyr::all_of(Variables)) %>%
    gtsummary::tbl_summary(
      type = list(dplyr::where(is.numeric) ~ "continuous"),
      statistic = list(gtsummary::all_continuous() ~ "{mean} ({sd})"),
      missing = IncludeMissing
    )

  return(Table1)
}
