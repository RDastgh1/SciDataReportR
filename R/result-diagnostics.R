# Keep the coverage table usable in reports. Summary fields describe the
# original analysis and can have different lengths from the table's columns.
.DiagnosticTable <- function(coverage, input_rows = NA_integer_, participants = NA_integer_,
                             excluded = NULL, failures = NULL, adjustment = NULL,
                             tests = NULL, warnings = NULL, ...) {
  if (is.null(coverage)) coverage <- data.frame()
  overview <- data.frame(
    InputRows = if (length(input_rows)) input_rows else NA_integer_,
    Participants = if (length(participants)) participants else NA_integer_,
    ExcludedRows = if (is.null(excluded)) NA_integer_ else length(excluded)
  )
  attr(coverage, "scidr_review") <- list(
    Overview = overview, ExcludedRows = excluded, Failures = failures,
    Adjustment = adjustment, Tests = tests, ModelWarnings = warnings, ...
  )
  class(coverage) <- unique(c("scidr_diagnostics", class(coverage)))
  coverage
}

#' @export
`$.scidr_diagnostics` <- function(x, name) {
  if (name %in% names(x)) return(NextMethod("$"))
  if (name == "Coverage") {
    attr(x, "scidr_review") <- NULL
    class(x) <- setdiff(class(x), "scidr_diagnostics")
    return(x)
  }
  review <- attr(x, "scidr_review", exact = TRUE)
  if (name == "Warnings") return(review$ModelWarnings)
  review[[name]]
}

.ScoreDiagnostics <- function(scores, preprocessing = NULL) {
  available <- lapply(as.data.frame(scores, optional = TRUE), is.finite)
  scored <- vapply(available, sum, integer(1))
  df_Coverage <- data.frame(Score = colnames(scores), Scored = unname(scored),
                            Missing = nrow(scores) - unname(scored))
  excluded <- which(!Reduce(`|`, available, init = rep(FALSE, nrow(scores))))
  .DiagnosticTable(df_Coverage, input_rows = nrow(scores), excluded = excluded,
    Missingness = preprocessing[intersect(c("VariableMissingness", "ParticipantMissingness",
      "MissingDataStrategy", "RowsImputed", "RowsTooMissingToImpute", "RowsAllMissing"), names(preprocessing))],
    ExcludedVariables = preprocessing[intersect(c("DroppedNonNumeric", "DroppedByVarianceFilter",
      "DroppedZeroVariance"), names(preprocessing))])
}

.InferenceDiagnostics <- function(coverage, results, metadata, failures = NULL, validation = NULL) {
  if (is.null(coverage)) coverage <- metadata[["ModelDiagnostics"]]
  if (is.null(coverage)) coverage <- metadata[["Models"]]
  if (!is.data.frame(failures) || !nrow(failures)) failures <- metadata[["Failed"]]
  fields <- intersect(c("Variable", "Outcome", "Predictor", "Group", "Model", "Term",
    "Test", "TestRole", "N", "NParticipants", "PValue", "PValueFDR", "AdjustedPValue",
    "Status", "Reason", "Note", "Converged", "Singular"), names(results))
  warnings <- unique(c(results[["Note"]], results[["Warning"]], results[["Warnings"]],
    coverage[["Flags"]], coverage[["Warning"]], coverage[["Warnings"]],
    if (is.data.frame(validation) && all(c("Note", "Status") %in% names(validation))) validation[["Note"]][which(validation[["Status"]] != "ok")],
    if (any(results[["Singular"]] %in% TRUE)) "Singular fit.",
    if (any(c(results[["Converged"]], coverage[["Converged"]]) %in% FALSE)) "Model did not converge."))
  adjustment <- metadata[["Adjustment"]]
  if (is.null(adjustment)) adjustment <- metadata[["FDRFamily"]]
  .DiagnosticTable(coverage, input_rows = metadata[["InputRows"]],
    participants = metadata[["Participants"]], excluded = metadata[["ExcludedRows"]],
    failures = failures, adjustment = adjustment, tests = results[, fields, drop = FALSE],
    warnings = warnings[!is.na(warnings) & nzchar(warnings)],
    Missingness = metadata[["Missingness"]], Validation = validation)
}
