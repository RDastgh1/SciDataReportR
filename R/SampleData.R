#' SampleData for practicing SciDataReportR functions
#'
#' A sample dataset adapted from the `AppliedPredictiveModeling` package with additional simulated variables, noise and missingness added. The original dataset Craig-Schapiro et al. (2011) describes a clinical study of 333 patients where
#' laboratory measurements were used to study Alzheimer's disease.
#'
#' @format ## `SampleData`
#' A data frame with 333 rows and 131 columns:
#' \describe{
#'   \item{Diagnosis}{Control or impaired}
#'   \item{age}{Age in years}
#'   \item{sex}{Coded 0 = Female, 1 = Male, left uncoded until [RevalueData()]
#'     is applied}
#'   \item{Genotype}{APOE genotype, one of E2E2, E2E3, E2E4, E3E3, E3E4, E4E4}
#'   \item{...}{127 further columns, almost all continuous protein and
#'     biomarker measurements}
#' }
#'
#' @details
#' Use [RevalueData()] with [SampleVariableTypes] to attach variable labels
#' and recode `sex` before summarizing the data. Several biomarkers have
#' missing values. Check the sample size for each analysis.
#'
#' @seealso [SampleVariableTypes] for the companion codebook, and
#'   [SimulatedPhenotypeData] for simulated measurements.
#'
#' @references
#' Kuhn M, Johnson K (2026). AppliedPredictiveModeling: Functions and Data
#' Sets for 'Applied Predictive Modeling'. R package version 1.2.0.
#' \doi{10.32614/CRAN.package.AppliedPredictiveModeling}
#'
#' @examples
#' data(SampleData)
#'
#' # 333 participants, 131 columns, two diagnosis groups.
#' dim(SampleData)
#' table(SampleData$Diagnosis)
#'
#' # The first columns are demographics; the rest are biomarkers.
#' names(SampleData)[1:10]
#'
#' # As shipped, it is unlabelled and `sex` is still a bare numeric code.
#' str(SampleData[, c("Diagnosis", "age", "sex", "Genotype", "AXL")])
#' sjlabelled::get_label(SampleData$age)
#'
#' \donttest{
#' data(SampleVariableTypes)
#'
#' # The codebook turns it into the labelled frame the other examples use.
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' FreezeTableHeader(
#'   utils::head(
#'     df_All[, c("Diagnosis", "age", "sex", "Genotype", "AXL", "tau", "p_tau")],
#'     8
#'   ),
#'   full_width = TRUE
#' )
#'
#' # Missingness is real and uneven, which is what makes it useful for
#' # demonstrating the QC functions.
#' missing_by_var <- sort(colMeans(is.na(SampleData)), decreasing = TRUE)
#' round(utils::head(missing_by_var[missing_by_var > 0], 10), 3)
#'
#' # A descriptive overview of a handful of the biomarkers.
#' CreateSummaryTable(
#'   data = df_All,
#'   variables = c("AXL", "Adiponectin", "Ferritin", "tau", "p_tau"),
#'   ScrollBoxHeight = "260px"
#' )
#' }
#' @source <http://appliedpredictivemodeling.com/data>
"SampleData"
