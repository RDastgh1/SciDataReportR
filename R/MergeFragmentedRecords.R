#' Merge fragmented records into a single observation
#'
#' Merges multiple rows representing fragments of the same observation
#' (e.g., participant visit, assessment session, study encounter, or
#' questionnaire administration) into a single row by selecting the
#' first non-missing value within each variable.
#'
#' Use this when data collection is interrupted and
#' restarted, resulting in multiple partial records for the same
#' participant and date. Examples include tablet-based questionnaires,
#' mobile applications, REDCap surveys, wearable device uploads, and
#' electronic assessments where internet connectivity or software issues
#' may split a single visit across multiple records.
#'
#' Rows are grouped by the combination of `id_var` and `date_var`.
#' Within each group, observations are ordered by `session_var`, and
#' the first non-missing value encountered for each variable is retained.
#'
#' @param data A data frame containing fragmented records.
#' @param id_var Character string specifying the participant identifier
#'   variable. Default is `"subject"`.
#' @param date_var Character string specifying the visit or assessment
#'   date variable. Default is `"date"`.
#' @param session_var Character string specifying the session identifier
#'   variable used to order fragmented records. Default is `"session"`.
#' @param keep_session Logical. If `TRUE`, the first session value
#'   encountered within each group is retained. Default is `TRUE`.
#' @param session_name Character string specifying the name of the
#'   retained session variable. Default is `"first_session"`.
#' @param n_rows_name Character string specifying the name of the
#'   variable recording the number of rows merged. Default is
#'   `"n_rows_collapsed"`.
#' @param arrange_desc_session Logical. If `TRUE`, records are ordered
#'   by descending session number before merging. Default is `FALSE`.
#' @param empty_strings_to_na Logical. If `TRUE`, empty character strings
#'   are converted to missing values prior to merging. Default is `TRUE`.
#'
#' @return
#' A data frame containing one row per unique combination of
#' `id_var` and `date_var`.
#'
#' Additional variables may include:
#' \describe{
#'   \item{n_rows_collapsed}{Number of fragmented rows merged.}
#'   \item{first_session}{First session value retained, if
#'   `keep_session = TRUE`.}
#' }
#'
#' @details
#' For each variable within a participant-date grouping, the function
#' returns the first non-missing value after sorting by session order.
#'
#' For example:
#'
#' \preformatted{
#' subject   date         session   Pulse    SBP
#' 101       2024-01-01   1         50       NA
#' 101       2024-01-01   2         NA       100
#'
#' becomes
#'
#' subject   date         Pulse    SBP
#' 101       2024-01-01   50       100
#' }
#'
#' Rows missing an ID or date are kept individually. Inspect
#' `attr(result, "Diagnostics")` for missing keys, repeated rows and conflicts.
#' @param conflicts Warn and keep the first nonmissing value ("warn"), stop
#'   on disagreement ("error"), or keep the first silently ("first").
#' @param df \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @examples
#' df_Sessions <- data.frame(
#'   subject = c(1, 1, 2), date = as.Date("2025-06-01"), session = c(1, 2, 1),
#'   score_a = c(9, NA, 8), score_b = c(NA, 7, 6)
#' )
#' Merge_FragmentedRecords(df_Sessions)

#' @export
#' @seealso [Merge_ByClosestTime()],
#'   [Merge_Validate()]
Merge_FragmentedRecords <- function(data,
    id_var = "subject",
    date_var = "date",
    session_var = "session",
    keep_session = TRUE,
    session_name = "first_session",
    n_rows_name = "n_rows_collapsed",
    arrange_desc_session = FALSE,
    empty_strings_to_na = TRUE,
    df = lifecycle::deprecated(),
    conflicts = c("warn", "error", "first")) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(df)) {
    lifecycle::deprecate_warn("19.15.0", "Merge_FragmentedRecords(df)", "Merge_FragmentedRecords(data)")
    data <- df
  }
  if (!missing(data)) df <- data


  stopifnot(is.data.frame(df))

  required_vars <- c(id_var, date_var, session_var)

  missing_vars <- setdiff(required_vars, names(df))

  if (length(missing_vars) > 0) {
    stop(
      "The following variables are missing from df: ",
      paste(missing_vars, collapse = ", ")
    )
  }

  if (empty_strings_to_na) {
    df <- df %>%
      dplyr::mutate(
        dplyr::across(
          dplyr::where(is.character),
          ~ dplyr::na_if(.x, "")
        )
      )
  }

  group_vars <- c(id_var, date_var)

  conflicts <- match.arg(conflicts)
  new_names <- c(n_rows_name, if (keep_session) session_name)
  if (anyDuplicated(required_vars) || anyDuplicated(new_names) || any(new_names %in% names(df))) {
    stop("Use distinct input and output column names.")
  }
  df <- dplyr::ungroup(df)
  vars_values <- setdiff(names(df), required_vars)
  missing <- .MissingMergeKeys(df, group_vars)
  row_key <- .ResolveScoreNames(".fragment", names(df))
  df[[row_key]] <- ifelse(missing, seq_len(nrow(df)), 0L)
  df_Groups <- df %>%
    dplyr::arrange(dplyr::across(dplyr::all_of(group_vars)),
      if (arrange_desc_session) dplyr::desc(.data[[session_var]]) else .data[[session_var]]) %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(c(group_vars, row_key))))
  df_Conflicts <- dplyr::bind_rows(lapply(vars_values, function(var) {
    multiple <- df_Groups %>%
      dplyr::summarise(Count = dplyr::n_distinct(.data[[var]], na.rm = TRUE), .groups = "drop") %>%
      dplyr::filter(.data$Count > 1L) %>%
      dplyr::select(dplyr::all_of(group_vars))
    multiple$Variable <- rep(var, nrow(multiple))
    multiple
  }))
  if (nrow(df_Conflicts)) {
    msg <- paste("Conflicting values in", paste(unique(df_Conflicts$Variable), collapse = ", "))
    if (conflicts == "error") stop(msg)
    if (conflicts == "warn") warning(msg, ". Retained the first nonmissing value by session.", call. = FALSE)
  }
  FirstValue <- function(x) x[which(!is.na(x))[1L]]
  df_Output <- df_Groups %>%
    dplyr::summarise("{n_rows_name}" := dplyr::n(),
      dplyr::across(dplyr::all_of(c(if (keep_session) session_var, vars_values)), FirstValue),
      .groups = "drop")
  df_Output[[row_key]] <- NULL
  if (keep_session) {
    names(df_Output)[names(df_Output) == session_var] <- session_name
    df_Output <- dplyr::relocate(df_Output, dplyr::all_of(session_name), .after = dplyr::all_of(date_var))
  }
  checks <- .MergeChecks(df, df[0, ], df_Output, group_vars, which(missing), integer())
  checks$VariablesAdded <- length(new_names)
  checks$Conflicts <- df_Conflicts
  attr(df_Output, "Diagnostics") <- checks
  df_Output
}
