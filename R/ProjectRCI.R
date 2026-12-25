
#' Project a trained RCI object onto new data
#'
#' Apply previously learned regression-based Reliable Change Index (RCI)
#' models to a new or expanded longitudinal dataset WITHOUT refitting models.
#'
#' Supports both wide and long data structures and returns:
#' - tidy longitudinal RCI values
#' - original data merged with projected RCI outputs
#' - publication-ready plots
#'
#' @param Object Deprecated. Use `object`.
#' @param data A data frame.
#' @param object A SciDataReportR_RCI object created with
#'   `RCI_CreateObject()`.
#' @param id_var Optional ID column override.
#'
#' @param ReturnCombinedData Append results to the original data.
#' @return See [RCI_CreateObject()]. The original models and thresholds are reused.
#'   Follow-ups without a matching reference model are listed in `Diagnostics`.
#'   An older model without visit-specific fits uses its original pooled fit.
#'
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param ID \strong{Deprecated} (since 19.15.0). Use \code{id_var} instead.
#' @examples
#' set.seed(42)
#' rci_data <- data.frame(
#'   id = rep(1:30, each = 2),
#'   visit = rep(c("Baseline", "Followup"), 30),
#'   Score = round(rnorm(60, mean = 50, sd = 10), 1)
#' )
#'
#' rci <- RCI_CreateObject(
#'   data = rci_data,
#'   variables = "Score",
#'   DataFormat = "long",
#'   id_var = "id",
#'   VisitColumn = "visit",
#'   BaselineVisit = "Baseline"
#' )
#'
#' projected <- RCI_Project(data = rci_data, object = rci, id_var = "id")
#' projected$Plots$Spaghetti$Score
#' @export
#' @seealso [RCI_CreateObject()],
#'   [FitLongitudinalMixedModels()]
RCI_Project <- function(data,
    object,
    id_var = NULL,
    Data = lifecycle::deprecated(),
    ID = lifecycle::deprecated(),
    ReturnCombinedData = TRUE,
    Object = lifecycle::deprecated()) {
  if (lifecycle::is_present(Object)) {
    if (!missing(object)) stop("Supply only one of Object and object.")
    lifecycle::deprecate_warn("23.0.0", "RCI_Project(Object)", "RCI_Project(object)")
    object <- Object
  }
  Object <- object
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "RCI_Project(Data)", "RCI_Project(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(ID)) {
    lifecycle::deprecate_warn("19.15.0", "RCI_Project(ID)", "RCI_Project(id_var)")
    id_var <- ID
  }
  if (!inherits(Object, "SciDataReportR_RCI") || is.null(Object$Metadata$VariablesUsed)) {
    stop("Supply a fitted RCI_CreateObject() result.")
  }
  metadata <- Object$Metadata
  if (!is.null(id_var)) metadata$IDColumn <- id_var
  metadata$ProjectionN <- nrow(data)
  metadata$ProjectionTimestamp <- Sys.time()
  metadata$SourceObjectTimestamp <- metadata$Timestamp
  .RunRCI(data, metadata, TRUE, ReturnCombinedData, Object)
}
