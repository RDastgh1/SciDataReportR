#' Interpolate continuous longitudinal measurements relative to a referent
#'
#' Estimate measurements at common target times independently for each
#' participant and variable. Time must already be numeric and aligned to a
#' referent of zero. No extrapolation or single-observation carrying is performed.
#'
#' @param data Longitudinal data frame, one row per participant/visit and one
#'   column per measurement. The input is not modified.
#' @param id_var Character scalar naming the participant ID column.
#' @param time_var Character scalar naming numeric time relative to zero.
#' @param variables Unique character vector of continuous numeric columns.
#' @param target_times Unique finite numeric target times. Default `c(3, 6, 9)`.
#' @param time_unit Character scalar describing the supplied time unit. Default
#'   `"months"`. No conversion is performed.
#' @param method One of `"monoH.FC"` (default), `"natural"`, `"fmm"`, or `"linear"`.
#' @param max_gap Optional positive finite maximum bracketing interval width.
#' @param max_distance Optional positive finite maximum distance from a target
#'   to each of its two supporting observations.
#' @param duplicate_times Duplicate participant/time policy: `"error"` (default),
#'   `"mean"`, or `"median"`. Aggregation uses nonmissing values per variable.
#' @param bounds Optional data frame with unique `Variable` entries and numeric
#'   `Lower` and `Upper` columns. Infinite limits are allowed, missing limits are
#'   not. Omitted variables are unrestricted.
#' @param overshoot_action One of `"missing"` (default), `"flag"`, or `"clamp"`.
#'   Applies to estimated values when the supporting cubic segment exceeds its
#'   endpoint range or the target estimate violates supplied bounds. Observed
#'   values are only flagged, never changed. Clamping uses the intersection of
#'   the local endpoint range and variable bounds; an empty intersection returns
#'   missing. Segment violations can be flagged even when the target is in range.
#' @param plots Logical; return built-in QC plots. No plots are saved.
#' @param plot_variables Optional unique subset of `variables` for trajectories.
#' @param plot_participants Optional unique participant IDs for trajectories.
#'   Both selectors must be supplied to generate trajectory pages.
#'
#' @details
#' Exact observations bypass gap restrictions. With exactly two usable times,
#' interpolation is linear and diagnostics record `Method = "linear"`.
#' Cubic segment extrema are checked analytically using derivative roots, with
#' a relative numerical tolerance of `1e-10`. Duplicate aggregation precedes
#' exact-observation detection. Missing times are excluded but their participants
#' remain in the output; nonmissing infinite times or measurements are errors.
#'
#' Visit proximity ignores measurement availability. Equally close visits use
#' the earlier time. Consult `Diagnostics` for variable-specific support rather
#' than treating `VisitTimeDiff` as measurement-specific evidence.
#'
#' Interpolating splines pass through observations, including measurement noise;
#' they do not supply uncertainty intervals. Targets on one trajectory are not
#' independent observations. All supplied usable visits contribute to fitting,
#' including visits after zero. No domains, transformations, or covariate merges
#' are calculated. Existing column labels are used without requiring a codebook.
#' R's `monoH.FC` preserves monotonicity for monotone data, but can overshoot
#' around turning points in nonmonotone data. The independent segment audit
#' detects these excursions too; the default rejects affected segments.
#'
#' @return A list containing:
#' \describe{
#'   \item{InterpolatedData}{One row per participant/target, preserving participant
#'   first-appearance and target input order. Contains the original ID column,
#'   `TargetTime`, `ClosestVisitTime`, `VisitTimeDiff`, and measurement columns.}
#'   \item{Diagnostics}{One row per participant/target/variable. `Value` is the
#'   returned estimate; `RawEstimate` precedes bounds handling; `Adjustment` is
#'   Value minus RawEstimate. Status is observed, interpolated, or missing.
#'   Includes reasons, actual method, usable observation count, closest usable
#'   observation, supporting times/values, distances, gap, segment extrema,
#'   `LocalBoundsViolation`, and `VariableBoundsViolation`. Missing reasons are
#'   no_observations, insufficient_observations, outside_range, max_gap,
#'   max_distance, numerical_failure, bounds_violation, or incompatible_bounds.
#'   Observed bound violations use reason observed_bounds_violation.}
#'   \item{VariableSummary}{Counts and percentages by variable/target, explicit
#'   participant denominators, missing-reason counts, flags, and gap summaries.}
#'   \item{Metadata}{Settings, labels, input dimensions, participant count,
#'   missing-time count, duplicate-key audit, and referent convention.}
#'   \item{Plots}{EstimationStatus, VariableCoverage, GapDistribution, FlagSummary,
#'   and Trajectories (a named list of pages of six panels). Trajectory curves
#'   show only supported portions and are generated only for selected cases.
#'   Empty list when plots is FALSE.}
#' }
#'
#' @references
#' Interpolation uses `stats::approxfun()` or `stats::splinefun()`.
#'
#' R Core Team (2026). R: A Language and Environment for Statistical
#' Computing. R Foundation for Statistical Computing, Vienna, Austria.
#'
#' @examples
#' df_Longitudinal <- data.frame(
#'   ID = rep(c("A", "B"), each = 4),
#'   Month = rep(c(0, 4, 8, 12), 2),
#'   Metabolite = c(10, 20, 12, 15, 6, 8, 7, 9)
#' )
#' vars_toInterpolate <- "Metabolite"
#' result <- InterpolateLongitudinalData(
#'   data = df_Longitudinal, id_var = "ID", time_var = "Month",
#'   variables = vars_toInterpolate, max_gap = 6,
#'   plot_variables = vars_toInterpolate, plot_participants = "A"
#' )
#' result$InterpolatedData
#' result$Plots$EstimationStatus
#' result$Plots$Trajectories[[1]]
#' @export
#' @seealso [FitLongitudinalMixedModels()],
#'   [PlotFeatureTrajectories()],
#'   [PlotSamplingSchedule()]
InterpolateLongitudinalData <- function(
    data, id_var, time_var, variables, target_times = c(3, 6, 9),
    time_unit = "months", method = "monoH.FC", max_gap = NULL,
    max_distance = NULL, duplicate_times = "error", bounds = NULL,
    overshoot_action = "missing", plots = TRUE,
    plot_variables = NULL, plot_participants = NULL) {
  Fail <- function(message) stop(message, call. = FALSE)
  IsName <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  IsNumeric <- function(x) is.numeric(x) && is.null(dim(x)) &&
    !inherits(x, c("Date", "POSIXt", "difftime", "integer64"))
  IsSelection <- function(x) is.character(x) && length(x) > 0L &&
    !anyNA(x) && !anyDuplicated(x) && all(nzchar(x))
  if (!is.data.frame(data) || !nrow(data) || anyNA(names(data)) ||
      any(!nzchar(names(data))) || anyDuplicated(names(data))) {
    Fail("`data` must be a nonempty data frame with unique column names.")
  }
  if (!IsName(id_var) || !IsName(time_var) || id_var == time_var ||
      !all(c(id_var, time_var) %in% names(data))) Fail("Supply distinct existing `id_var` and `time_var` names.")
  if (!IsSelection(variables) || !all(variables %in% names(data)) ||
      any(variables %in% c(id_var, time_var))) Fail("`variables` must uniquely name measurement columns, excluding ID and time.")
  reserved <- c("TargetTime", "ClosestVisitTime", "VisitTimeDiff", "Variable", "Label",
    "Value", "RawEstimate", "Adjustment", "Status", "Reason", "Method", "NObservations",
    "ClosestObservationTime", "ObservationTimeDiff", "BeforeTime", "AfterTime",
    "BeforeValue", "AfterValue", "BeforeDistance", "AfterDistance", "Gap",
    "SegmentMinimum", "SegmentMaximum", "LocalBoundsViolation", "VariableBoundsViolation")
  if (id_var %in% c(reserved, "NRows", "NVariablesAffected") || any(variables %in% reserved)) {
    Fail("ID or measurement names collide with reserved output columns.")
  }
  if (time_var %in% c("NRows", "NVariablesAffected")) Fail("Time name collides with duplicate-audit columns.")
  ids <- data[[id_var]]
  if (!is.null(dim(ids)) || !(is.character(ids) || is.factor(ids) || (IsNumeric(ids) && all(is.finite(ids)))) ||
      anyNA(ids) || any(!nzchar(trimws(as.character(ids))))) Fail("Participant IDs must be nonmissing, nonblank character, factor, or finite numeric values.")
  if (!all(vapply(data[c(time_var, variables)], IsNumeric, logical(1)))) Fail("Time and measurements must be continuous numeric columns.")
  if (any(vapply(data[c(time_var, variables)], function(x) any(!is.na(x) & !is.finite(x)), logical(1)))) {
    Fail("Time and measurements cannot contain nonmissing nonfinite values.")
  }
  if (!IsNumeric(target_times) || !length(target_times) || any(!is.finite(target_times)) || anyDuplicated(target_times)) {
    Fail("`target_times` must contain unique finite numeric values.")
  }
  if (!IsName(time_unit)) Fail("`time_unit` must be a nonempty character scalar.")
  method <- match.arg(method, c("monoH.FC", "natural", "fmm", "linear"))
  duplicate_times <- match.arg(duplicate_times, c("error", "mean", "median"))
  overshoot_action <- match.arg(overshoot_action, c("missing", "flag", "clamp"))
  for (limit in list(max_gap, max_distance)) {
    if (!is.null(limit) && (!IsNumeric(limit) || length(limit) != 1L || !is.finite(limit) || limit <= 0)) {
      Fail("`max_gap` and `max_distance` must be NULL or positive finite numeric scalars.")
    }
  }
  if (!is.logical(plots) || length(plots) != 1L || is.na(plots)) Fail("`plots` must be TRUE or FALSE.")
  if (!is.null(plot_variables) && (!IsSelection(plot_variables) || !all(plot_variables %in% variables))) {
    Fail("`plot_variables` must be a unique nonempty subset of `variables`.")
  }
  if (!is.null(plot_participants) && (!length(plot_participants) || anyNA(plot_participants) ||
      anyDuplicated(plot_participants) || !all(plot_participants %in% ids))) Fail("`plot_participants` must uniquely select existing IDs.")
  lower <- stats::setNames(rep(-Inf, length(variables)), variables)
  upper <- stats::setNames(rep(Inf, length(variables)), variables)
  if (!is.null(bounds)) {
    if (!is.data.frame(bounds) || !all(c("Variable", "Lower", "Upper") %in% names(bounds)) ||
        !is.character(bounds$Variable) || anyNA(bounds$Variable) || anyDuplicated(bounds$Variable) ||
        !all(bounds$Variable %in% variables) || !IsNumeric(bounds$Lower) || !IsNumeric(bounds$Upper) ||
        anyNA(bounds$Lower) || anyNA(bounds$Upper) || any(bounds$Lower > bounds$Upper) ||
        any(bounds$Lower == Inf) || any(bounds$Upper == -Inf)) Fail("`bounds` requires unique selected Variable names and valid numeric Lower/Upper limits.")
    lower[bounds$Variable] <- bounds$Lower
    upper[bounds$Variable] <- bounds$Upper
  }
  labels <- ScidrDisplayLabels(data, variables)
  participant_ids <- unique(ids)
  participant_index <- match(ids, participant_ids)
  valid_time <- !is.na(data[[time_var]])
  df_Keys <- tibble::tibble(ParticipantIndex = participant_index[valid_time], Time = data[[time_var]][valid_time])
  df_Duplicates <- df_Keys %>% dplyr::count(.data$ParticipantIndex, .data$Time, name = "NRows") %>%
    dplyr::filter(.data$NRows > 1L)
  if (nrow(df_Duplicates) && duplicate_times == "error") Fail("Duplicate participant/time keys found; choose `duplicate_times = 'mean'` or 'median' explicitly.")
  df_DuplicateAudit <- tibble::as_tibble(stats::setNames(list(participant_ids[df_Duplicates$ParticipantIndex]), id_var))
  df_DuplicateAudit[[time_var]] <- df_Duplicates$Time
  df_DuplicateAudit$NRows <- df_Duplicates$NRows
  duplicate_variables <- character()
  df_DuplicateAudit$NVariablesAffected <- integer(nrow(df_Duplicates))
  for (j in seq_len(nrow(df_Duplicates))) {
    rows <- which(participant_index == df_Duplicates$ParticipantIndex[j] & valid_time &
      data[[time_var]] == df_Duplicates$Time[j])
    affected <- variables[vapply(data[rows, variables, drop = FALSE], function(x) sum(!is.na(x)) > 1L, logical(1))]
    duplicate_variables <- union(duplicate_variables, affected)
    df_DuplicateAudit$NVariablesAffected[j] <- length(affected)
  }

  Outside <- function(value, lo, hi) {
    lo_scale <- if (is.finite(lo)) abs(lo) else 0
    hi_scale <- if (is.finite(hi)) abs(hi) else 0
    lo_tolerance <- 1e-10 * pmax(.Machine$double.xmin, abs(value), lo_scale)
    hi_tolerance <- 1e-10 * pmax(.Machine$double.xmin, abs(value), hi_scale)
    any(value < lo - lo_tolerance | value > hi + hi_tolerance)
  }
  Prepare <- function(times, values) {
    keep <- !is.na(times) & !is.na(values)
    x <- times[keep]
    y <- values[keep]
    if (anyDuplicated(x)) {
      ordered_times <- sort(unique(x))
      Aggregate <- if (duplicate_times == "median") stats::median else mean
      y <- vapply(ordered_times, function(t) Aggregate(y[x == t]), numeric(1))
      x <- ordered_times
    } else {
      ordering <- order(x)
      x <- x[ordering]
      y <- y[ordering]
    }
    actual_method <- if (length(x) == 2L) "linear" else method
    fit <- if (length(x) < 2L) NULL else if (actual_method == "linear") {
      stats::approxfun(x, y, rule = 1)
    } else tryCatch(stats::splinefun(x, y, method = actual_method), error = function(e) NULL)
    segments <- vector("list", max(0L, length(x) - 1L))
    for (j in seq_along(segments)) {
      h <- x[j + 1L] - x[j]
      values_segment <- y[c(j, j + 1L)]
      if (actual_method != "linear" && !is.null(fit)) {
        slopes <- fit(x[c(j, j + 1L)], deriv = 1)
        a <- 2 * y[j] - 2 * y[j + 1L] + h * sum(slopes)
        b <- -3 * y[j] + 3 * y[j + 1L] - h * (2 * slopes[1L] + slopes[2L])
        cc <- h * slopes[1L]
        coefficients <- c(cc, 2 * b, 3 * a)
        if (all(is.finite(coefficients)) && any(coefficients != 0)) {
          roots <- polyroot(coefficients)
          roots <- Re(roots[abs(Im(roots)) < 1e-9 & Re(roots) > 0 & Re(roots) < 1])
          values_segment <- c(values_segment, fit(x[j] + h * roots))
        }
      }
      finite <- all(is.finite(values_segment))
      segments[[j]] <- list(Minimum = if (finite) min(values_segment) else NA_real_,
        Maximum = if (finite) max(values_segment) else NA_real_,
        Violation = finite && Outside(values_segment, min(y[c(j, j + 1L)]), max(y[c(j, j + 1L)])))
    }
    list(x = x, y = y, Fit = fit, Method = actual_method, Segments = segments)
  }
  Evaluate <- function(prepared, target, variable) {
    x <- prepared$x
    y <- prepared$y
    out <- list(Value = NA_real_, RawEstimate = NA_real_, Adjustment = NA_real_,
      Status = "missing", Reason = NA_character_, Method = NA_character_, NObservations = length(x),
      ClosestObservationTime = NA_real_, ObservationTimeDiff = NA_real_,
      BeforeTime = NA_real_, AfterTime = NA_real_, BeforeValue = NA_real_, AfterValue = NA_real_,
      BeforeDistance = NA_real_, AfterDistance = NA_real_, Gap = NA_real_,
      SegmentMinimum = NA_real_, SegmentMaximum = NA_real_,
      LocalBoundsViolation = FALSE, VariableBoundsViolation = FALSE)
    if (!length(x)) {
      out$Reason <- "no_observations"
      return(out)
    }
    nearest <- which.min(abs(x - target))
    out$ClosestObservationTime <- x[nearest]
    out$ObservationTimeDiff <- abs(x[nearest] - target)
    exact <- match(target, x)
    if (!is.na(exact)) {
      out$Value <- out$RawEstimate <- y[exact]
      out$Adjustment <- 0
      out$Status <- "observed"
      out$Method <- "observed"
      out$VariableBoundsViolation <- Outside(y[exact], lower[[variable]], upper[[variable]])
      if (out$VariableBoundsViolation) out$Reason <- "observed_bounds_violation"
      return(out)
    }
    if (length(x) < 2L) {
      out$Reason <- "insufficient_observations"
      return(out)
    }
    if (target < x[1L] || target > x[length(x)]) {
      out$Reason <- "outside_range"
      return(out)
    }
    j <- findInterval(target, x)
    out$BeforeTime <- x[j]
    out$AfterTime <- x[j + 1L]
    out$BeforeValue <- y[j]
    out$AfterValue <- y[j + 1L]
    out$BeforeDistance <- target - x[j]
    out$AfterDistance <- x[j + 1L] - target
    out$Gap <- x[j + 1L] - x[j]
    if (!is.null(max_gap) && out$Gap > max_gap) {
      out$Reason <- "max_gap"
      return(out)
    }
    if (!is.null(max_distance) && max(out$BeforeDistance, out$AfterDistance) > max_distance) {
      out$Reason <- "max_distance"
      return(out)
    }
    out$Method <- prepared$Method
    if (is.null(prepared$Fit)) {
      out$Reason <- "numerical_failure"
      return(out)
    }
    raw <- prepared$Fit(target)
    out$RawEstimate <- raw
    segment <- prepared$Segments[[j]]
    out$SegmentMinimum <- segment$Minimum
    out$SegmentMaximum <- segment$Maximum
    if (!is.finite(raw) || !is.finite(segment$Minimum) || !is.finite(segment$Maximum)) {
      out$Reason <- "numerical_failure"
      return(out)
    }
    out$LocalBoundsViolation <- segment$Violation
    out$VariableBoundsViolation <- Outside(raw, lower[[variable]], upper[[variable]])
    value <- raw
    if (out$LocalBoundsViolation || out$VariableBoundsViolation) {
      out$Reason <- "bounds_violation"
      if (overshoot_action == "missing") return(out)
      if (overshoot_action == "clamp") {
        lo <- max(min(y[c(j, j + 1L)]), lower[[variable]])
        hi <- min(max(y[c(j, j + 1L)]), upper[[variable]])
        if (lo > hi) {
          out$Reason <- "incompatible_bounds"
          return(out)
        }
        value <- min(max(raw, lo), hi)
      }
    }
    out$Value <- value
    out$Adjustment <- value - raw
    out$Status <- "interpolated"
    out
  }

  n_targets <- length(target_times)
  row_index <- rep(seq_along(participant_ids), each = n_targets)
  df_Result <- tibble::as_tibble(stats::setNames(list(participant_ids[row_index]), id_var))
  df_Result$TargetTime <- rep(target_times, times = length(participant_ids))
  df_Result$ClosestVisitTime <- NA_real_
  df_Result$VisitTimeDiff <- NA_real_
  for (variable in variables) df_Result[[variable]] <- NA_real_
  diagnostic_rows <- vector("list", length(participant_ids) * length(variables))
  trajectory_cases <- list()
  groups <- split(seq_len(nrow(data)), factor(participant_index, levels = seq_along(participant_ids)))
  for (i in seq_along(participant_ids)) {
    rows <- groups[[i]]
    times <- data[[time_var]][rows]
    visit_times <- sort(unique(times[!is.na(times)]))
    output_rows <- (i - 1L) * n_targets + seq_len(n_targets)
    if (length(visit_times)) {
      closest <- vapply(target_times, function(t) visit_times[which.min(abs(visit_times - t))], numeric(1))
      df_Result$ClosestVisitTime[output_rows] <- closest
      df_Result$VisitTimeDiff[output_rows] <- abs(closest - target_times)
    }
    for (v in seq_along(variables)) {
      variable <- variables[v]
      prepared <- Prepare(times, data[[variable]][rows])
      df_Diagnostic <- dplyr::bind_rows(lapply(target_times, function(t) Evaluate(prepared, t, variable)))
      df_Diagnostic[[id_var]] <- participant_ids[rep(i, n_targets)]
      df_Diagnostic$TargetTime <- target_times
      df_Diagnostic$Variable <- variable
      df_Diagnostic$Label <- labels[[variable]]
      diagnostic_rows[[(i - 1L) * length(variables) + v]] <- df_Diagnostic
      df_Result[[variable]][output_rows] <- df_Diagnostic$Value
      if (plots && variable %in% plot_variables && participant_ids[i] %in% plot_participants) {
        trajectory_cases[[length(trajectory_cases) + 1L]] <- list(
          ID = as.character(participant_ids[i]), Variable = variable,
          Prepared = prepared, Estimates = df_Diagnostic)
      }
    }
  }
  df_Diagnostics <- dplyr::bind_rows(diagnostic_rows)
  df_Diagnostics <- df_Diagnostics[order(match(df_Diagnostics[[id_var]], participant_ids),
    match(df_Diagnostics$TargetTime, target_times), match(df_Diagnostics$Variable, variables)), ]
  df_Diagnostics <- df_Diagnostics[c(id_var, "TargetTime", "Variable", "Label",
    setdiff(names(df_Diagnostics), c(id_var, "TargetTime", "Variable", "Label")))]
  for (variable in variables) attr(df_Result[[variable]], "label") <- labels[[variable]]
  SafeQuantile <- function(x, probability) {
    x <- x[is.finite(x)]
    if (length(x)) unname(stats::quantile(x, probability)) else NA_real_
  }
  df_Summary <- df_Diagnostics %>%
    dplyr::group_by(.data$Variable, .data$Label, .data$TargetTime) %>%
    dplyr::summarise(NParticipants = dplyr::n(), NObserved = sum(.data$Status == "observed"),
      NInterpolated = sum(.data$Status == "interpolated"), NMissing = sum(.data$Status == "missing"),
      PctObserved = 100 * .data$NObserved / .data$NParticipants,
      PctInterpolated = 100 * .data$NInterpolated / .data$NParticipants,
      PctMissing = 100 * .data$NMissing / .data$NParticipants,
      PctAvailable = 100 * (.data$NObserved + .data$NInterpolated) / .data$NParticipants,
      NLocalBoundsViolation = sum(.data$LocalBoundsViolation),
      NVariableBoundsViolation = sum(.data$VariableBoundsViolation),
      NAdjusted = sum(!is.na(.data$Adjustment) & .data$Adjustment != 0),
      MedianGap = SafeQuantile(.data$Gap, 0.5), P95Gap = SafeQuantile(.data$Gap, 0.95),
      .groups = "drop")
  reasons <- c("no_observations", "insufficient_observations", "outside_range", "max_gap",
    "max_distance", "numerical_failure", "bounds_violation", "incompatible_bounds")
  summary_keys <- paste(match(df_Summary$Variable, variables), match(df_Summary$TargetTime, target_times), sep = ":")
  diagnostic_keys <- paste(match(df_Diagnostics$Variable, variables), match(df_Diagnostics$TargetTime, target_times), sep = ":")
  for (reason in reasons) {
    counts <- tabulate(match(diagnostic_keys[df_Diagnostics$Status == "missing" &
      !is.na(df_Diagnostics$Reason) & df_Diagnostics$Reason == reason], summary_keys), nbins = nrow(df_Summary))
    df_Summary[[paste0("NMissing_", reason)]] <- counts
  }
  df_Summary <- df_Summary[order(match(df_Summary$Variable, variables), match(df_Summary$TargetTime, target_times)), ]
  plot_list <- if (plots) ScidrInterpolationPlots(df_Diagnostics, df_Summary, trajectory_cases,
    Evaluate, target_times, time_unit, length(duplicate_variables)) else list()
  list(InterpolatedData = df_Result, Diagnostics = df_Diagnostics, VariableSummary = df_Summary,
    Metadata = list(Call = match.call(), IDVariable = id_var, TimeVariable = time_var,
      Variables = variables, Labels = labels, TargetTimes = target_times, TimeUnit = time_unit,
      Method = method, MaxGap = max_gap, MaxDistance = max_distance,
      DuplicateTimes = duplicate_times, Bounds = bounds, OvershootAction = overshoot_action,
      InputDimensions = dim(data), NParticipants = length(participant_ids),
      MissingTimeRows = sum(!valid_time), DuplicateAudit = df_DuplicateAudit,
      DuplicateVariables = duplicate_variables,
      Referent = 0, Extrapolation = FALSE, NumericalTolerance = 1e-10,
      PlotVariables = plot_variables, PlotParticipants = plot_participants,
      GapSummaryPopulation = "All bracketed targets, including gap-rejected estimates",
      StatusDenominator = "Participant-target-variable combinations"), Plots = plot_list)
}

# Internal plotting implementation; the public function returns all plot objects.
ScidrInterpolationPlots <- function(df_Diagnostics, df_Summary, trajectory_cases,
    Evaluate, target_times, time_unit, n_duplicate_variables) {
  CountBreaks <- function(limits) unique(round(pretty(limits, n = 4)))
  df_Status <- df_Diagnostics %>%
    dplyr::mutate(DisplayStatus = ifelse(.data$Status == "missing", .data$Reason, .data$Status)) %>%
    dplyr::count(.data$TargetTime, .data$DisplayStatus, name = "N") %>%
    dplyr::group_by(.data$TargetTime) %>%
    dplyr::mutate(Percent = 100 * .data$N / sum(.data$N)) %>% dplyr::ungroup()
  df_Flags <- tibble::tibble(
    Flag = c("Duplicate times resolved", "No observations", "Insufficient observations", "Excessive gap",
      "Excessive endpoint distance", "Local bounds violation", "Variable bounds violation"),
    NVariables = c(n_duplicate_variables, vapply(c("no_observations", "insufficient_observations", "max_gap", "max_distance"),
      function(reason) length(unique(df_Diagnostics$Variable[!is.na(df_Diagnostics$Reason) & df_Diagnostics$Reason == reason])), integer(1)),
      length(unique(df_Diagnostics$Variable[df_Diagnostics$LocalBoundsViolation])),
      length(unique(df_Diagnostics$Variable[df_Diagnostics$VariableBoundsViolation]))))
  output <- list(
    EstimationStatus = ggplot2::ggplot(df_Status, ggplot2::aes(x = factor(.data$TargetTime, levels = target_times),
      y = .data$Percent, fill = .data$DisplayStatus)) + ggplot2::geom_col() + ggplot2::theme_bw() +
      ggplot2::labs(x = paste0("Target time (", time_unit, ")"), y = "Participant-variable estimates (%)", fill = "Status / reason"),
    VariableCoverage = ggplot2::ggplot(df_Summary, ggplot2::aes(x = .data$PctAvailable)) +
      ggplot2::geom_histogram(binwidth = 5, boundary = 0) + ggplot2::facet_wrap(~TargetTime) +
      ggplot2::scale_y_continuous(breaks = CountBreaks) +
      ggplot2::theme_bw() + ggplot2::labs(x = "Participants with available values (%)", y = "Number of variables"),
    GapDistribution = ggplot2::ggplot(df_Summary,
      ggplot2::aes(x = .data$MedianGap, y = .data$P95Gap)) +
      ggplot2::geom_point(alpha = 0.4, na.rm = TRUE) + ggplot2::facet_wrap(~TargetTime) + ggplot2::theme_bw() +
      ggplot2::scale_x_continuous(n.breaks = 3) + ggplot2::scale_y_continuous(n.breaks = 3) +
      ggplot2::labs(x = paste0("Median bracketing gap (", time_unit, ")"), y = paste0("95th percentile gap (", time_unit, ")")),
    FlagSummary = ggplot2::ggplot(df_Flags, ggplot2::aes(x = .data$NVariables, y = .data$Flag)) +
      ggplot2::geom_col() + ggplot2::scale_x_continuous(breaks = CountBreaks) +
      ggplot2::theme_bw() + ggplot2::labs(x = "Number of variables", y = NULL),
    Trajectories = list())
  if (!length(trajectory_cases)) return(output)
  for (page in seq_len(ceiling(length(trajectory_cases) / 6))) {
    cases <- trajectory_cases[seq.int((page - 1L) * 6 + 1L, min(page * 6L, length(trajectory_cases)))]
    point_rows <- curve_rows <- estimate_rows <- list()
    panel_labels <- vapply(cases, function(case) paste(case$ID, case$Estimates$Label[1L], sep = " | "), character(1))
    panel_labels <- make.unique(panel_labels)
    for (k in seq_along(cases)) {
      case <- cases[[k]]
      prepared <- case$Prepared
      panel <- panel_labels[k]
      point_rows[[k]] <- tibble::tibble(Panel = panel, Time = prepared$x, Value = prepared$y)
      df_Estimates <- case$Estimates
      estimate_rows[[k]] <- tibble::tibble(Panel = panel, Time = df_Estimates$TargetTime,
        Value = df_Estimates$Value, Status = df_Estimates$Status)
      for (j in seq_along(prepared$Segments)) {
        # Exclude exact endpoints when testing support; observed endpoints alone
        # must not draw a bridge through an unsupported interval.
        midpoint <- mean(prepared$x[c(j, j + 1L)])
        support <- Evaluate(prepared, midpoint, case$Variable)
        if (support$Status == "missing" && (is.na(support$Reason) ||
            support$Reason != "bounds_violation")) next
        times <- seq(prepared$x[j], prepared$x[j + 1L], length.out = 101L)
        values <- vapply(times, function(t) Evaluate(prepared, t, case$Variable)$Value, numeric(1))
        # A separate run prevents lines spanning portions rejected by bounds.
        run <- cumsum(is.na(values))
        curve_rows[[length(curve_rows) + 1L]] <- tibble::tibble(Panel = panel,
          Time = times, Value = values, Segment = paste(k, j, run, sep = ":"))
      }
    }
    df_Points <- dplyr::bind_rows(point_rows)
    df_Estimates <- dplyr::bind_rows(estimate_rows)
    df_Curves <- if (length(curve_rows)) dplyr::bind_rows(curve_rows) else
      tibble::tibble(Panel = character(), Time = numeric(), Value = numeric(), Segment = character())
    output$Trajectories[[paste0("Page", page)]] <- ggplot2::ggplot(data = df_Estimates) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
      ggplot2::geom_line(data = df_Curves, ggplot2::aes(x = .data$Time, y = .data$Value, group = .data$Segment), na.rm = TRUE) +
      ggplot2::geom_point(data = df_Points, ggplot2::aes(x = .data$Time, y = .data$Value), colour = "grey40") +
      ggplot2::geom_point(data = df_Estimates[!is.na(df_Estimates$Value), ], ggplot2::aes(x = .data$Time, y = .data$Value, shape = .data$Status),
        colour = "#0072B2", size = 2.5, na.rm = TRUE) +
      ggplot2::facet_wrap(~Panel, scales = "free_y", ncol = 2) + ggplot2::theme_bw() +
      ggplot2::labs(x = paste0("Time from referent (", time_unit, ")"), y = "Value", shape = "Estimate status")
  }
  output
}
