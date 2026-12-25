#' Merge Two Data Frames by Closest Time
#'
#' Merge two data frames based on the closest time in the specified time columns.
#' It optionally merges using one or more matching variables (e.g., IDs).
#' The resulting merged data frame contains the closest time matches and time differences.
#'
#' @param DataFrame1 A data frame containing the first set of data.
#' @param DataFrame2 A data frame containing the second set of data.
#' @param TimeVar1 The name of the time variable in DataFrame1 (as a string).
#' @param TimeVar2 The name of the time variable in DataFrame2 (as a string).
#' @param keys Optional. Character vector of variable(s) to merge by.
#'                Must exist in BOTH data frames and be in the same order.
#' @param is_date Logical. Indicates whether the time variables are dates (TRUE) or POSIXct (FALSE).
#'
#' @param max_time_difference Largest allowed absolute gap in `time_units`.
#'   The default is unlimited. A gap equal to the limit is included.
#' @param time_units Use "days", "hours", "minutes" or "seconds". Defaults to
#'   days for dates and seconds for timestamps. Numeric times must already use
#'   the requested units (default seconds).
#' @param direction Match the closest record, or require a record on or
#'   before ("earlier") or on or after ("later") the first time.
#' @param ties For equal gaps choose "earlier", "later", "first" in input
#'   order, or "error". Identical timestamps use input order and are flagged.
#' @return A list containing `merged_dataframe` in the original row order,
#'   signed numeric `time_differences`, `time_units` and `Diagnostics`.
#'   Inspect `Diagnostics$Matches` for source row numbers, ties and exclusions.
#' @section Checking the match:
#' A positive gap means the second record came later. Missing times or keys
#' never match. Unmatched rows keep their original data and receive missing
#' values for the added columns. A lab can be used for more than one visit.
#' Omitting keys allows matches across participants.
#'
#' In the example, three participants are matched within two weeks, while the
#' fourth has only a lab predating the visit by more than seven months - that
#' row should be dropped rather than analyzed as if the two measurements were
#' contemporaneous. Always inspect `time_differences` before using the merged
#' data.
#'
#' @import dplyr
#' @import tidyr
#' @examples
#' # Clinic visits with blood pressure
#' visits <- data.frame(
#'   id         = c("A", "B", "C", "D"),
#'   visit_date = as.Date(c("2024-03-01", "2024-05-20", "2024-02-10",
#'                          "2024-04-01")),
#'   sbp        = c(120, 135, 128, 142)
#' )
#'
#' # Lab draws (multiple per participant, on different dates)
#' labs <- data.frame(
#'   id         = c("A", "A", "B", "B", "C", "D"),
#'   lab_date   = as.Date(c("2024-01-05", "2024-03-10", "2024-01-20",
#'                          "2024-06-01", "2024-02-15", "2023-08-15")),
#'   creatinine = c(0.9, 1.1, 0.8, 1.0, 1.2, 1.4)
#' )
#'
#' ShowTable <- function(x, caption = NULL) {
#'   kableExtra::kable_styling(
#'     knitr::kable(x, format = "html", caption = caption),
#'     bootstrap_options = c("striped", "hover", "condensed"),
#'     full_width = FALSE
#'   )
#' }
#'
#' # The two tables do not line up
#' ShowTable(visits, "Clinic visits")
#' ShowTable(labs, "Lab draws")
#'
#' # For each visit, attach the lab drawn closest in time (within participant)
#' res <- Merge_ByClosestTime(
#'   visits, labs,
#'   TimeVar1 = "visit_date",
#'   TimeVar2 = "lab_date",
#'   keys = "id",
#'   is_date = TRUE
#' )
#'
#' res$Diagnostics$Matches
#' # To exclude distant labs during matching, set max_time_difference = 14.
#' # One row per visit, with the nearest lab attached
#' ShowTable(res$merged_dataframe, "Visits with nearest lab")
#'
#' # The gap for each match, which decides whether it is usable
#' ShowTable(
#'   data.frame(
#'     id = res$merged_dataframe$id,
#'     visit_date = res$merged_dataframe$visit_date,
#'     DaysToNearestLab = as.numeric(res$time_differences)
#'   ),
#'   "Time gap between each visit and its matched lab"
#' )
#'
#' @param MergeBy \strong{Deprecated} (since 19.15.0). Use \code{keys} instead.
#' @export
#' @seealso [Merge_FragmentedRecords()],
#'   [Merge_Validate()]

Merge_ByClosestTime <- function(DataFrame1,
    DataFrame2,
    TimeVar1,
    TimeVar2,
    keys = NULL,
    is_date = FALSE,
    MergeBy = lifecycle::deprecated(),
    max_time_difference = Inf, time_units = NULL,
    direction = c("closest", "earlier", "later"),
    ties = c("earlier", "later", "first", "error")) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(MergeBy)) {
    lifecycle::deprecate_warn("19.15.0", "Merge_ByClosestTime(MergeBy)", "Merge_ByClosestTime(keys)")
    keys <- MergeBy
  }
  direction <- match.arg(direction)
  ties <- match.arg(ties)
  if (!is.numeric(max_time_difference) || length(max_time_difference) != 1L ||
      is.na(max_time_difference) || max_time_difference < 0) stop("Use a nonnegative max_time_difference.")
  if (!is.data.frame(DataFrame1) || !is.data.frame(DataFrame2) ||
      length(TimeVar1) != 1L || length(TimeVar2) != 1L ||
      !TimeVar1 %in% names(DataFrame1) || !TimeVar2 %in% names(DataFrame2) ||
      !all(keys %in% intersect(names(DataFrame1), names(DataFrame2)))) stop("Check the time and key columns.")
  df_Left <- dplyr::ungroup(DataFrame1)
  df_Right <- dplyr::ungroup(DataFrame2)
  if (is_date) {
    df_Left[[TimeVar1]] <- lubridate::as_date(df_Left[[TimeVar1]])
    df_Right[[TimeVar2]] <- lubridate::as_date(df_Right[[TimeVar2]])
  }
  x <- df_Left[[TimeVar1]]
  y <- df_Right[[TimeVar2]]
  dates <- inherits(x, "Date") && inherits(y, "Date")
  stamps <- inherits(x, "POSIXt") && inherits(y, "POSIXt")
  if (!dates && !stamps && !(is.numeric(x) && is.numeric(y))) {
    stop("Both time columns must be dates, timestamps or numeric. Use is_date = TRUE for date strings.")
  }
  if (is.null(time_units)) time_units <- if (dates) "days" else "seconds"
  time_units <- match.arg(time_units, c("days", "hours", "minutes", "seconds"))
  seconds <- switch(time_units, days = 86400, hours = 3600, minutes = 60, seconds = 1)
  scale <- if (dates) 86400 / seconds else if (stamps) 1 / seconds else 1
  x <- as.numeric(x)
  y <- as.numeric(y)
  left <- seq_along(x)
  right <- seq_along(y)
  missing_left <- .MissingMergeKeys(df_Left, keys)
  missing_right <- .MissingMergeKeys(df_Right, keys)
  groups <- rep(1L, length(x) + length(y))
  if (length(keys)) {
    KeyFrame <- function(data) {
      data[, keys, drop = FALSE] %>% dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
    }
    groups <- dplyr::bind_rows(KeyFrame(df_Left), KeyFrame(df_Right)) %>%
      dplyr::group_by(dplyr::across(dplyr::everything())) %>% dplyr::group_indices()
  }
  usable <- !missing_right & is.finite(y)
  candidates <- split(right[usable], groups[length(x) + right][usable])
  matched <- rep(NA_integer_, length(x))
  tied <- rep(FALSE, length(x))
  reason <- rep("No eligible record", length(x))
  reason[!is.finite(x)] <- "Missing time"
  reason[missing_left] <- "Missing key"
  for (i in left[!missing_left & is.finite(x)]) {
    rows <- candidates[[as.character(groups[i])]]
    gap <- (y[rows] - x[i]) * scale
    eligible <- abs(gap) <= max_time_difference
    if (direction == "earlier") eligible <- eligible & gap <= 0
    if (direction == "later") eligible <- eligible & gap >= 0
    if (!any(eligible)) next
    closest <- rows[eligible & abs(gap) == min(abs(gap[eligible]))]
    tied[i] <- length(closest) > 1L
    if (tied[i] && ties == "error") stop("Tied matches for row ", i)
    matched[i] <- switch(ties, earlier = closest[which.min(y[closest])],
      later = closest[which.max(y[closest])], closest[1L])
    reason[i] <- "Matched"
  }
  gap <- (y[matched] - x) * scale
  index <- .ResolveScoreNames(".source_row", union(names(df_Left), names(df_Right)))
  df_Right <- df_Right[, setdiff(names(df_Right), keys), drop = FALSE]
  df_Right[[index]] <- right
  df_Left[[index]] <- matched
  df_Output <- dplyr::left_join(df_Left, df_Right, by = index, na_matches = "never", relationship = "many-to-one")
  df_Output[[index]] <- NULL
  checks <- .MergeChecks(DataFrame1, DataFrame2, df_Output, keys, left[is.na(matched)], setdiff(right, matched))
  checks$Matches <- tibble::tibble(LeftRow = left, RightRow = matched, TimeDifference = gap,
    Tied = tied, Reused = !is.na(matched) & (duplicated(matched) | duplicated(matched, fromLast = TRUE)),
    Status = reason)
  checks$TimeUnits <- time_units
  checks$MissingTimeRight <- which(!is.finite(y))
  list(merged_dataframe = df_Output, time_differences = gap, time_units = time_units, Diagnostics = checks)
}
