#' Fictional longitudinal observations and codebook
#'
#' Use these fully simulated data to practice working with repeated visits,
#' missing measurements and mixed variable types. All groups, symptoms and
#' scores are fictional. The data do not describe a real study.
#'
#' @format `SimulatedLongitudinalData` has 1,312 attended visits and 44 columns.
#'   The 300 participants each have a baseline visit. Follow-up visits are
#'   scheduled at 3, 6, 12 and 18 months. The combination of `ID` and `Visit`
#'   identifies each row.
#'   \describe{
#'     \item{ID, Group, Site}{Participant identifier, study group and site.}
#'     \item{Visit}{Scheduled month, with zero for baseline.}
#'     \item{VisitDate, DaysSinceBaseline}{Observed date and elapsed days.}
#'     \item{Dropout}{One on the last observed visit for a participant who
#'       withdrew early, zero otherwise.}
#'     \item{Symptom_A to Symptom_Q}{Binary responses, zero for no and one for yes.}
#'     \item{Severity_A to Severity_F}{Ordered responses from zero (none) to three (high).}
#'     \item{Score_A to Score_H}{Continuous scores. Higher scores indicate greater burden.}
#'     \item{Measure_A to Measure_F}{Continuous measurements in arbitrary units.}
#'   }
#'   `SimulatedLongitudinalVariableTypes` has one row per variable with the
#'   name, label, category, type, value mapping, missing code, recode flag and notes.
#' @details Missed visits have no row. Missing answers at an attended visit
#'   are `NA`. Use [RevalueData()] to attach labels and decode responses.
#'   Select one visit for independent participant comparisons. Use elapsed
#'   days to plot actual visit timing.
#' @examples
#' data(SimulatedLongitudinalData)
#' data(SimulatedLongitudinalVariableTypes)
#' df_Visits <- RevalueData(
#'   SimulatedLongitudinalData, SimulatedLongitudinalVariableTypes
#' )$RevaluedData
#' df_Baseline <- subset(df_Visits, Visit == "Baseline")
#' table(df_Baseline$Group, df_Baseline$Site)
#' table(df_Visits$Visit, df_Visits$Dropout)
#' @seealso [PlotTimeSwimmer()], [PlotDirectionalHeatmaps()]
#' @name SimulatedLongitudinalData
#' @aliases SimulatedLongitudinalVariableTypes
#' @usage data(SimulatedLongitudinalData)
#'   data(SimulatedLongitudinalVariableTypes)
#' @docType data
NULL
