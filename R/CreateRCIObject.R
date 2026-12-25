
#' Create a Reliable Change Index (RCI) object
#'
#' Learn regression-based Reliable Change Index (RCI) models relative to a
#' user-defined reference visit and calculate projected RCI values.
#'
#' Supports both wide and long longitudinal data structures.
#'
#' Long format is recommended for datasets with more than two visits.
#'
#' @param data A data frame.
#' @param variables Character vector of canonical variable names.
#' @param DataFormat Either "wide" or "long".
#' @param id_var ID column.
#' @param Method Currently only "regression" is supported.
#'
#' @param BaselineSpecifier Baseline visit identifier for wide data.
#' @param FollowupSpecifier Follow-up visit identifier for wide data.
#' @param SpecifierPosition Either "suffix" or "prefix".
#'
#' @param VisitColumn Visit column for long data.
#' @param VisitOrder Optional ordering of visits.
#' @param BaselineVisit Reference visit used for RCI calculations.
#'
#' @param Confidence Confidence interval threshold.
#' @param Relabel Logical; use variable labels when available.
#'
#'
#' @param visit_map Optional named list for wide data, one entry per variable.
#'   Give exact column names by visit. For example, supply
#'   `list(CRP = c(BL = "CRP_BL", FU6 = "CRP_FU6"))` with `BaselineVisit = "BL"`.
#'   This replaces the specifiers and is saved for projection.
#' @param ReturnCombinedData Append scores and classifications to the original rows.
#' @details
#' Supply one row per participant and visit in long data, or one row per
#' participant in wide data. For example, use `BaselineSpecifier = "_BL"` and
#' `FollowupSpecifier = "_FU"` for columns like CRP_BL, CRP_FU6 and CRP_FU12.
#' Automatic matching accepts the exact follow-up specifier or a numeric
#' visit suffix. Other matching columns such as CRP_FU6_flag are reported
#' and excluded. Use `visit_map` for other naming conventions.
#'
#' Each follow-up is regressed on baseline separately for each variable.
#' The intercept and slope capture the change expected in the reference group
#' at that visit, including any average practice effect. Visit labels determine
#' the interval. Individual differences in elapsed time are not modeled.
#' Use at least five complete pairs with variation in baseline and residuals.
#'
#' The RCI is the observed minus predicted follow-up divided by the reference
#' residual standard deviation. With `Confidence = 0.95`, an RCI of 2 is a
#' reliable increase. An increase may represent worsening for symptom scores.
#' These are normal cutoffs for standardized residuals, not prediction intervals.
#' In-sample classifications are descriptive. Use [RCI_Project()] for new data.
#'
#' @return A SciDataReportR_RCI object. `RCIValues` contains scored pairs.
#' `Scores` and optional `CombinedData` follow input order, with missing scores
#' for baseline and excluded rows. `GeneratedVariables` lists the new columns.
#' `RCIValues$OutsideReferenceRange`
#' flags baseline values outside the range used to fit that visit's model.
#' `Diagnostics` reports exclusions and model status by variable and visit.
#' `Models` stores the fits by variable and, in `ByVisit`, by follow-up.
#' `Variables`, `Metadata` and `Plots` contain labels, settings and figures.
#'
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Variables \strong{Deprecated} (since 19.15.0). Use \code{variables} instead.
#' @param ID \strong{Deprecated} (since 19.15.0). Use \code{id_var} instead.
#'
#' @references
#' The regression model uses `stats::lm()`.
#'
#' R Core Team (2026). R: A Language and Environment for Statistical
#' Computing. R Foundation for Statistical Computing, Vienna, Austria.
#'
#' @examples
#' # Simulate a baseline visit and two follow-ups.
#' df_Visits <- expand.grid(ID = 1:30, Visit = c("Baseline", "Month 3", "Month 6"))
#' baseline <- rep(65:79, 2)
#' df_Visits$Pulse <- baseline[df_Visits$ID] + rep(c(0, 1, -2, 2, -1, 3, -3),
#'   length.out = nrow(df_Visits))
#' df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == "Month 3"] <- 96
#' df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == "Month 6"] <- 51
#' rci <- RCI_CreateObject(
#'   data = df_Visits, variables = "Pulse", DataFormat = "long",
#'   id_var = "ID", VisitColumn = "Visit", BaselineVisit = "Baseline"
#' )
#'
#' # Individual trajectories across visits
#' rci$Plots$Spaghetti$Pulse
#'
#' # Participant-level reliable-change values
#' rci$Plots$Waterfall$Pulse
#'
#' # Baseline values relative to reliable change
#' rci$Plots$Quadrant$Pulse
#' @export
#' @seealso [RCI_Project()],
#'   [FitLongitudinalMixedModels()]
RCI_CreateObject <- function(data,
    variables,
    DataFormat = c("wide", "long"),
    id_var,
    Method = "regression",
    BaselineSpecifier = NULL,
    FollowupSpecifier = NULL,
    SpecifierPosition = c("suffix", "prefix"),
    VisitColumn = NULL,
    VisitOrder = NULL,
    BaselineVisit = NULL,
    Confidence = 0.95,
    Relabel = TRUE,
    Data = lifecycle::deprecated(),
    Variables = lifecycle::deprecated(),
    ID = lifecycle::deprecated(),
    ReturnCombinedData = TRUE,
    visit_map = NULL) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "RCI_CreateObject(Data)", "RCI_CreateObject(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(Variables)) {
    lifecycle::deprecate_warn("19.15.0", "RCI_CreateObject(Variables)", "RCI_CreateObject(variables)")
    variables <- Variables
  }
  if (!missing(variables)) Variables <- variables
  if (lifecycle::is_present(ID)) {
    lifecycle::deprecate_warn("19.15.0", "RCI_CreateObject(ID)", "RCI_CreateObject(id_var)")
    id_var <- ID
  }
  if (!missing(id_var)) ID <- id_var


  DataFormat <- match.arg(DataFormat)
  SpecifierPosition <- match.arg(SpecifierPosition)

  if (!identical(Method, "regression")) stop("Only Method = 'regression' is supported.")
  if (!is.numeric(Confidence) || length(Confidence) != 1L || !is.finite(Confidence) ||
      Confidence <= 0 || Confidence >= 1) stop("Confidence must be between zero and one.")
  if (!is.null(visit_map) && (DataFormat != "wide" || !is.null(BaselineSpecifier) || !is.null(FollowupSpecifier))) {
    stop("Use visit_map for wide data without baseline or follow-up specifiers.")
  }
  if (DataFormat == "wide" && is.null(BaselineVisit)) BaselineVisit <- BaselineSpecifier
  metadata <- list(Method = Method, Confidence = Confidence,
    ZThreshold = stats::qnorm((1 - Confidence) / 2, lower.tail = FALSE),
    DataFormat = DataFormat, VisitMap = visit_map, BaselineVisit = BaselineVisit, VariablesUsed = variables,
    N = nrow(data), IDColumn = id_var, VisitColumn = VisitColumn, VisitOrder = VisitOrder,
    BaselineSpecifier = BaselineSpecifier, FollowupSpecifier = FollowupSpecifier,
    SpecifierPosition = SpecifierPosition, Timestamp = Sys.time())
  .RunRCI(data, metadata, Relabel, ReturnCombinedData)
}
