#' Pair participants and calculate follow-up minus baseline
#'
#' Shared by the metabolite and protein workflows. Only participants with a
#' recorded, consistent group at both visits are included. Duplicate ID and
#' visit combinations stop the calculation. No statistical tests are run.
#'
#' @param data Long data with one row per participant and visit.
#' @param id_var,visit_var,group_var Identifier, visit, and group column names.
#' @param feature_vars Numeric feature variable names.
#'   Ordered measurements use level ranks (1, 2, 3, ...).
#' @param baseline,followup Two distinct visit values.
#' @return A list with `Changes` (one row per eligible participant), `Audit`
#'   (unmatched IDs, group exclusions and missing values by feature) and
#'   `Metadata` (visit labels and direction of change).
#' @keywords internal
#' @export
#' @seealso [FitLongitudinalMixedModels()],
#'   [PlotFeatureTrajectories()],
#'   [InterpolateLongitudinalData()],
#'   [RCI_CreateObject()]
#' @examples
#' df_Visits <- expand.grid(ID = 1:12, Visit = 0:3)
#' df_Visits$Pulse <- 70 + 4 * sin(df_Visits$ID) + df_Visits$Visit
#' df_Visits$Group <- ifelse(df_Visits$ID <= 6, "Control", "Case")
#' fit <- PrepareVisitChanges(df_Visits, "ID", "Visit", "Group", "Pulse", 0, 3)
#' fit$Audit
#' fit$Changes
PrepareVisitChanges <- function(data, id_var, visit_var, group_var, feature_vars, baseline, followup) {
  if (!is.data.frame(data)) stop("data must be a data frame.")
  vars_Required <- c(id_var, visit_var, group_var, feature_vars)
  if (!is.character(vars_Required) || anyNA(vars_Required) || anyDuplicated(vars_Required) || !all(vars_Required %in% names(data))) stop("Required variable names must be distinct columns in data.")
  data <- .ScoreOrdinals(data, feature_vars)
  if (!length(feature_vars) || !all(vapply(data[feature_vars], is.numeric, logical(1)))) stop("feature_vars must name numeric features.")
  if (length(baseline) != 1L || length(followup) != 1L || is.na(baseline) || is.na(followup) || as.character(baseline) == as.character(followup)) stop("baseline and followup must be distinct visit values.")
  id <- as.character(data[[id_var]])
  visit <- as.character(data[[visit_var]])
  selected <- !is.na(visit) & visit %in% c(as.character(baseline), as.character(followup))
  missing_ids <- sum(selected & (is.na(id) | !nzchar(trimws(id))))
  valid <- selected & !is.na(id) & nzchar(trimws(id))
  df_Visits <- data[valid, vars_Required, drop = FALSE]
  keys <- df_Visits[, c(id_var, visit_var), drop = FALSE]
  duplicated_keys <- duplicated(keys) | duplicated(keys, fromLast = TRUE)
  if (any(duplicated_keys)) stop("Duplicate participant-visit keys: ", sum(duplicated_keys), " rows; resolve them before analysis.")
  df_Baseline <- df_Visits[as.character(df_Visits[[visit_var]]) == as.character(baseline), , drop = FALSE]
  df_Followup <- df_Visits[as.character(df_Visits[[visit_var]]) == as.character(followup), , drop = FALSE]
  baseline_ids <- as.character(df_Baseline[[id_var]])
  followup_ids <- as.character(df_Followup[[id_var]])
  paired_ids <- baseline_ids[baseline_ids %in% followup_ids]
  df_Baseline <- df_Baseline[match(paired_ids, baseline_ids), , drop = FALSE]
  df_Followup <- df_Followup[match(paired_ids, followup_ids), , drop = FALSE]
  baseline_group <- as.character(df_Baseline[[group_var]])
  followup_group <- as.character(df_Followup[[group_var]])
  missing_group <- is.na(baseline_group) | is.na(followup_group) |
    !nzchar(trimws(baseline_group)) | !nzchar(trimws(followup_group))
  inconsistent <- !missing_group & baseline_group != followup_group
  eligible <- !missing_group & !inconsistent
  df_Changes <- df_Baseline[eligible, c(id_var, group_var), drop = FALSE]
  df_Missingness <- dplyr::bind_rows(lapply(feature_vars, function(feature) {
    baseline_value <- df_Baseline[[feature]][eligible]
    followup_value <- df_Followup[[feature]][eligible]
    usable <- is.finite(baseline_value) & is.finite(followup_value)
    data.frame(Feature = feature, EligiblePairs = sum(eligible), MissingBaseline = sum(!is.finite(baseline_value)), MissingFollowup = sum(!is.finite(followup_value)), CompletePairs = sum(usable))
  }))
  for (feature in feature_vars) {
    baseline_value <- df_Baseline[[feature]][eligible]
    followup_value <- df_Followup[[feature]][eligible]
    change <- followup_value - baseline_value
    change[!is.finite(baseline_value) | !is.finite(followup_value)] <- NA_real_
    df_Changes[[feature]] <- change
    attr(df_Changes[[feature]], "label") <- ScidrDisplayLabels(data, feature)[[feature]]
  }
  list(Changes = df_Changes,
    Audit = list(MissingIDRows = missing_ids, DuplicateKeyRows = 0L,
      MissingVisitRows = sum(is.na(visit)), OtherVisitRows = sum(!is.na(visit) & !selected),
      BaselineOnlyIDs = setdiff(baseline_ids, followup_ids), FollowupOnlyIDs = setdiff(followup_ids, baseline_ids),
      MissingGroupIDs = paired_ids[missing_group], InconsistentGroupIDs = paired_ids[inconsistent],
      CompleteParticipantPairs = length(paired_ids), EligibleParticipantPairs = sum(eligible), FeatureMissingness = df_Missingness),
    Metadata = list(Baseline = as.character(baseline), Followup = as.character(followup),
      ChangeDirection = "followup minus baseline"))
}
