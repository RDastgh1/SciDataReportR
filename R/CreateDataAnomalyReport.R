#' Create a report of potential data errors
#'
#' Identify unusual observations and potential data errors. Generate an
#' interactive HTML report and an Excel workbook for review. The original
#' dataset is unchanged.
#'
#' @param Title Deprecated. Use `title`.
#' @param data A data frame with uniquely named columns.
#' @param variables Model input columns, as in [Anomaly_Detect()]. NULL
#'   (default) selects all supported columns except ID and strata.
#' @param id_var Optional participant ID column name, retained for review.
#' @param stratify_by Optional character vector defining independent fits.
#' @param file Destination `.html` path for the explorer, in an existing
#'   directory. NULL (default) writes `DataAnomalyReview_<date>.html` into
#'   `output_dir`. The workbook replaces the extension with `.xlsx`.
#' @param output_dir Directory used when `file` is NULL. Default the working
#'   directory.
#' @param longitudinal NULL (default) for cross-sectional screening only, or a
#'   named list of [Anomaly_DetectLongitudinal()] arguments, at least
#'   `time_var` and `variables`, run on the same `data` and added to the same
#'   queue as a second analysis.
#' @param title Dashboard title, also the report heading.
#' @param workbook Write the Excel review workbook? Default TRUE. Requires
#'   optional openxlsx and jsonlite.
#' @param explorer Write the standalone HTML explorer? Default TRUE. Requires
#'   optional DT and htmltools.
#' @param codebook Optional presentation codebook as in [Anomaly_Detect()].
#' @param top_n Positive integer limit per method and stratum for unclassified
#'   score-only candidates added to the queue. Default 10.
#' @param layout Workbook layout. `"compact"` (the default) writes one visible
#'   sheet of one-line rows carrying the columns a reviewer scans and the
#'   editable decision fields; the supporting sheets and the remaining columns
#'   are hidden rather than dropped, so decisions still import. `"full"` shows
#'   every sheet and column with wrapped multi-line cells.
#' @param review_variables Optional character vector of screened column names
#'   limiting which findings the HTML explorer lists; whole-record findings are
#'   always listed. Detection and the Excel workbook are unaffected, so the
#'   workbook remains the complete record of findings.
#' @param overwrite Allow replacement of existing files? Default FALSE.
#' @param ... Passed to [Anomaly_Detect()], for example `methods`,
#'   `thresholds`, `flag_percentile`, `method_args`, or the temporal arguments.
#'   The same `...` is not forwarded to the longitudinal detector; supply those
#'   settings inside `longitudinal`.
#' @section Output files:
#' Open the HTML report to explore flagged observations by participant.
#' Use the Excel workbook to record decisions and corrections. Review each
#' flag before changing the data.
#'
#' To show only selected variables in the HTML report, use `review_variables`.
#' Whole-record findings are still shown. The workbook includes all findings
#' in the review queue. Check the identifiers in both files before sharing.
#'
#' @return Invisibly, a list with `Queue` (the `AnomalyReviewQueue`), `Results`
#'   (named list of detection results) and `Files` (named character vector of
#'   the paths written). Each written file is also reported with a message.
#' @family data anomalies
#' @seealso [Anomaly_Detect()], [Anomaly_Explore()],
#'   [Anomaly_SummarizeDecisions()]
#' @examples
#' \donttest{
#' df_Visits <- data.frame(ID = 1:60, Visit = as.Date("2024-01-01") + c(0:58, 900))
#' if (all(vapply(c("DT", "htmltools", "openxlsx", "jsonlite"),
#'                requireNamespace, logical(1), quietly = TRUE))) {
#'   review <- Anomaly_CreateReport(df_Visits, "Visit", id_var = "ID",
#'     methods = "dates", file = tempfile(fileext = ".html"))
#'   review$Files
#'   head(review$Queue$Issues)
#'   names(review$Results)
#' }
#' }
#' @export
Anomaly_CreateReport <- function(data, variables = NULL, id_var = NULL,
    stratify_by = NULL, file = NULL, output_dir = ".", longitudinal = NULL,
    title = "Data anomaly review", workbook = TRUE, explorer = TRUE,
    codebook = NULL, top_n = 10, overwrite = FALSE, review_variables = NULL,
    layout = c("compact", "full"), ...,
    Title = lifecycle::deprecated()) {
  if (lifecycle::is_present(Title)) {
    if (!missing(title)) stop("Supply only one of Title and title.")
    lifecycle::deprecate_warn("23.0.0", "Anomaly_CreateReport(Title)", "Anomaly_CreateReport(title)")
    title <- Title
  }
  Title <- title
  layout <- match.arg(layout)
  for (arg in c("workbook", "explorer", "overwrite")) {
    value <- get(arg)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) stop(arg, " must be TRUE or FALSE.", call. = FALSE)
  }
  if (!explorer && !workbook) stop("Enable at least one of explorer or workbook.", call. = FALSE)
  if (!is.character(Title) || length(Title) != 1L || is.na(Title)) stop("Title must be one string.", call. = FALSE)
  if (!is.null(longitudinal) && (!is.list(longitudinal) || !length(longitudinal) ||
      is.null(names(longitudinal)) || any(!nzchar(names(longitudinal))) || anyDuplicated(names(longitudinal))))
    stop("longitudinal must be NULL or a uniquely named list of Anomaly_DetectLongitudinal() arguments.", call. = FALSE)
  if (!is.null(longitudinal) && any(c("data", "codebook") %in% names(longitudinal)))
    stop("longitudinal must not set data or codebook; those are shared with the cross-sectional screen.", call. = FALSE)
  if (is.null(file)) {
    if (!is.character(output_dir) || length(output_dir) != 1L || is.na(output_dir)) stop("output_dir must be one path.", call. = FALSE)
    if (!dir.exists(output_dir)) stop("Directory does not exist: ", output_dir, call. = FALSE)
    file <- file.path(output_dir, paste0("DataAnomalyReview_", format(Sys.Date(), "%Y_%m_%d"), ".html"))
  }
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file)) stop("file must be one path.", call. = FALSE)
  if (!dir.exists(dirname(file))) stop("Directory does not exist: ", dirname(file), call. = FALSE)
  fn_Workbook <- paste0(tools::file_path_sans_ext(file), ".xlsx")
  for (destination in c(if (explorer) file, if (workbook) fn_Workbook))
    if (file.exists(destination) && !overwrite) stop("File exists; use overwrite = TRUE: ", destination, call. = FALSE)

  settings <- list(...)
  methods <- if ("methods" %in% names(settings)) settings$methods else
    eval(formals(Anomaly_Detect)$methods)
  if (!is.null(longitudinal)) methods <- c(methods, if ("methods" %in% names(longitudinal))
    longitudinal$methods else eval(formals(Anomaly_DetectLongitudinal)$methods))
  explain <- identical(tryCatch(settings$explanation_args$method, error = function(e) NULL), "shap")
  ScidrAnomalyRequireDependencies(ScidrAnomalyDependencies(methods = unique(methods),
    explorer = explorer, workbook = workbook, plots = explorer, explain = explain))

  results <- list()
  results$`Cross-sectional` <- do.call(Anomaly_Detect, c(list(data = data, variables = variables,
    id_var = id_var, stratify_by = stratify_by, codebook = codebook), settings))
  if (!is.null(longitudinal)) {
    arguments <- longitudinal
    if (is.null(arguments$id_var)) arguments$id_var <- id_var
    if (is.null(arguments$stratify_by)) arguments$stratify_by <- stratify_by
    results$Longitudinal <- do.call(Anomaly_DetectLongitudinal,
      c(list(data = data, codebook = codebook), arguments))
  }
  queue <- Anomaly_CreateReviewQueue(results, top_n = top_n, codebook = codebook)

  files <- character()
  if (explorer) files["Explorer"] <- Anomaly_SaveExplorer(queue, file = file,
    overwrite = overwrite, title = title, variables = review_variables)
  if (workbook) {
    Anomaly_ExportReviewQueue(queue, fn_Workbook, overwrite = overwrite, layout = layout)
    files["Workbook"] <- fn_Workbook
    message("Wrote workbook: ", fn_Workbook)
  }
  message(nrow(queue$Issues), " issue(s) for review. Flags are review candidates, not confirmed errors.")
  invisible(list(Queue = queue, Results = results, Files = files))
}
