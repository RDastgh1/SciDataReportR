#' Fit longitudinal linear mixed-effects models
#'
#' Fit one linear mixed-effects model per measurement using `lmerTest::lmer()`.
#' Each participant has a random intercept. With a group variable, the
#' time-by-group interaction tests whether the average slopes differ by group.
#' Time is numeric. The model does not include random slopes.
#' Wide data use REML and coefficient t-tests by default. Long data use
#' maximum likelihood and Type III F-tests. P-values are adjusted across
#' features separately for each term.
#'
#' Each model requires at least two time points. Coverage counts include only
#' assayed, finite measurements with complete model variables. `Observed`
#' counts measurements before group and covariate exclusions. Each participant
#' and draw must have a single finite time. Numeric factor labels in long
#' data are read as values. Ordered measurements use their level ranks.
#'
#' @param data Input data frame, either one row per draw (wide) or one row per
#'   draw and feature (long).
#'   Ordered measurements use level ranks (1, 2, 3, ...).
#' @param participant_id,draw_id,time_var Names of participant, draw, and time columns.
#' @param profile `"wide"` uses one row per participant and draw, with one column
#'   per feature. The defaults are REML and coefficient t-tests. `"long"` uses one
#'   row per participant, draw and feature. The defaults are maximum likelihood and
#'   Type III F-tests. Specify `reml` and `term_test` explicitly when comparing
#'   profiles.
#' @param feature_vars Numeric feature columns, required for `"wide"`.
#' @param feature_var,value_var Feature identifier and value columns, required for `"long"`.
#' @param group_var Optional categorical group variable for time-by-group interaction.
#' @param covariates Optional fixed-effect covariate column names.
#' @param assay_status Optional long-format assay-status column.
#' @param unassayed_status Status identifying unassayed measurements.
#' @param codebook Optional data frame with `Variable` and `Label` columns.
#' @param min_participants,min_measurements Minimum observed coverage.
#' @param adjust_method Method for AdjustedPValue within each term. FDR always uses BH.
#' @param reml Optional override for REML; `NULL` uses the profile default.
#' @param term_test Optional `"coefficient"` or `"type3"` override; `NULL` uses
#'   the profile default. Overrides may not reproduce the source package.
#' @details `Results$Test` identifies the test for each row. Coefficient t-tests
#' give an estimate and standard error for each coefficient. A Type III F-test
#' tests a whole term and has no single coefficient estimate for that row.
#' Use `Diagnostics` for feature coverage and `Diagnostics$Failures` for skipped fits.
#' @return Review `$Coverage` for observed measurements, `$Results$N` for the
#' fitted sample size and `$Failures` for skipped features. `$Results` includes
#' model terms, test results and fit notes. BH adjustment is separate for each term
#' across features. `$Models`, `$ModelData` and `$Metadata` retain the fits, long
#' data and settings.
#'
#' @references
#' `lmerTest::lmer()` fits the mixed models using `lme4`.
#'
#' Kuznetsova A, Brockhoff PB, Christensen RHB (2017). lmerTest Package:
#' Tests in Linear Mixed Effects Models. Journal of Statistical Software,
#' 82(13), 1-26. \doi{10.18637/jss.v082.i13}
#'
#' Bates D, Mächler M, Bolker B, Walker S (2015). Fitting Linear
#' Mixed-Effects Models Using lme4. Journal of Statistical Software, 67(1),
#' 1-48. \doi{10.18637/jss.v067.i01}
#'
#' @examples
#' library(dplyr)
#'
#' set.seed(42)
#' df_Visits <- expand.grid(ID = 1:30, Month = c(0, 3, 6))
#' df_Visits$Draw <- seq_len(nrow(df_Visits))
#' df_Visits$Marker <- rnorm(30)[df_Visits$ID] +
#'   0.2 * df_Visits$Month + rnorm(nrow(df_Visits))
#' fit <- FitLongitudinalMixedModels(
#'   data = df_Visits, participant_id = "ID", draw_id = "Draw",
#'   time_var = "Month", profile = "wide", feature_vars = "Marker"
#' )
#' fit$Coverage
#' fit$Failures
#' fit$Results %>% dplyr::select(Term, Estimate, PValue, FDR)
#'
#' @export
#' @seealso [PlotFeatureTrajectories()],
#'   [InterpolateLongitudinalData()]
FitLongitudinalMixedModels <- function(data, participant_id, draw_id, time_var,
    profile = c("wide", "long"), feature_vars = NULL, feature_var = NULL,
    value_var = NULL, group_var = NULL, covariates = NULL, assay_status = NULL,
    unassayed_status = "not_assayed", codebook = NULL, min_participants = 5,
    min_measurements = 8, adjust_method = "BH", reml = NULL, term_test = NULL) {
  if (!requireNamespace("lmerTest", quietly = TRUE) || !requireNamespace("lme4", quietly = TRUE)) stop("Install the optional lmerTest and lme4 packages.")
  profile <- match.arg(profile)
  if (!is.data.frame(data)) stop("data must be a data frame.")
  if (is.null(reml)) reml <- identical(profile, "wide")
  if (!is.logical(reml) || length(reml) != 1L || is.na(reml)) stop("reml must be TRUE or FALSE.")
  if (is.null(term_test)) term_test <- if (profile == "wide") "coefficient" else "type3"
  term_test <- match.arg(term_test, c("coefficient", "type3"))
  adjust_method <- match.arg(adjust_method, stats::p.adjust.methods)
  for (threshold in list(min_participants, min_measurements)) if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold) || threshold < 1) stop("Coverage thresholds must be positive finite numbers.")
  vars_Keys <- c(participant_id, draw_id, time_var)
  if (!is.character(vars_Keys) || length(vars_Keys) != 3L || anyNA(vars_Keys) || anyDuplicated(vars_Keys)) stop("participant_id, draw_id, and time_var must be distinct column names.")
  if (!is.null(group_var) && (!is.character(group_var) || length(group_var) != 1L || is.na(group_var))) stop("group_var must be NULL or a column name.")
  if (!is.null(covariates) && (!is.character(covariates) || anyNA(covariates) || anyDuplicated(covariates))) stop("covariates must be unique column names.")
  if (!all(vars_Keys %in% names(data))) stop("Requested columns are missing from data.")
  for (key in c(participant_id, draw_id)) {
    if (anyNA(data[[key]]) || any(!nzchar(trimws(as.character(data[[key]]))))) {
      stop("Missing participant or draw identifiers.")
    }
  }
  if (profile == "wide") {
    if (!is.character(feature_vars) || !length(feature_vars) || anyNA(feature_vars) || anyDuplicated(feature_vars)) stop("feature_vars must name unique feature columns.")
    vars_Required <- c(vars_Keys, feature_vars, group_var, covariates)
    if (anyDuplicated(vars_Required)) stop("Use distinct columns for each model role.")
    if (any(!vars_Required %in% names(data))) stop("Requested columns are missing from data.")
    if (!is.numeric(data[[time_var]]) || any(!is.finite(data[[time_var]])) || anyDuplicated(data[c(participant_id, draw_id)])) stop("Wide input requires numeric time and unique participant-draw keys.")
    data <- .ScoreOrdinals(data, feature_vars)
    if (!all(vapply(data[feature_vars], is.numeric, logical(1)))) stop("Wide features must be numeric.")
    if (!is.null(assay_status)) stop("assay_status is supported for long input only.")
    labels <- ScidrDisplayLabels(data, feature_vars)
    df_Long <- tidyr::pivot_longer(data, cols = dplyr::all_of(feature_vars), names_to = ".Feature", values_to = ".Value")
    df_Long$.Unassayed <- FALSE
    vars_Features <- feature_vars
    model_id <- participant_id
    model_time <- time_var
    model_group <- group_var
  } else {
    if (!is.character(feature_var) || length(feature_var) != 1L || is.na(feature_var) || !is.character(value_var) || length(value_var) != 1L || is.na(value_var)) stop("feature_var and value_var must name columns for long input.")
    vars_Required <- c(vars_Keys, feature_var, value_var, group_var, covariates, assay_status)
    if (anyDuplicated(vars_Required)) stop("Use distinct columns for each model role.")
    if (any(!vars_Required %in% names(data))) stop("Requested columns are missing from data.")
    ReadMeasurement <- function(x) {
      if (is.factor(x)) x <- as.character(x)
      value <- suppressWarnings(as.numeric(x))
      if (any(is.na(value) & !is.na(x))) stop("Long input requires numeric measurements and times.")
      value
    }
    data <- .ScoreOrdinals(data, value_var)
    df_Long <- data.frame(PatientID = as.character(data[[participant_id]]), DrawID = as.character(data[[draw_id]]),
      Time = ReadMeasurement(data[[time_var]]), .Feature = as.character(data[[feature_var]]),
      .Value = ReadMeasurement(data[[value_var]]), stringsAsFactors = FALSE)
    df_Long$Group <- if (is.null(group_var)) "All patients" else data[[group_var]]
    status <- if (is.null(assay_status)) rep("assayed", nrow(data)) else as.character(data[[assay_status]])
    status[is.na(status) | !nzchar(status)] <- "assayed"
    df_Long$.Unassayed <- tolower(status) == tolower(unassayed_status)
    if (any(covariates %in% names(df_Long))) stop("Rename covariates that overlap with model columns.")
    if (length(covariates)) df_Long <- dplyr::bind_cols(df_Long, data[, covariates, drop = FALSE])
    if (any(!is.finite(df_Long$Time)) || any(is.na(df_Long$.Feature) | !nzchar(df_Long$.Feature))) stop("Long input requires finite time and nonmissing feature identifiers.")
    if (anyDuplicated(df_Long[c("PatientID", "DrawID", ".Feature")])) stop("Duplicate participant-draw-feature keys.")
    df_Draws <- unique(df_Long[c("PatientID", "DrawID", "Time")])
    if (anyDuplicated(df_Draws[c("PatientID", "DrawID")])) stop("Inconsistent time within participant and draw.")
    vars_Features <- sort(unique(df_Long$.Feature))
    labels <- stats::setNames(vars_Features, vars_Features)
    model_id <- "PatientID"
    model_time <- "Time"
    model_group <- if (is.null(group_var)) NULL else "Group"
  }
  if (!is.null(codebook)) {
    if (!is.data.frame(codebook) || !all(c("Variable", "Label") %in% names(codebook)) || anyDuplicated(codebook$Variable)) stop("codebook must contain unique Variable and Label columns.")
    matched <- match(vars_Features, codebook$Variable)
    has_label <- !is.na(matched) & !is.na(codebook$Label[matched]) & nzchar(as.character(codebook$Label[matched]))
    labels[has_label] <- as.character(codebook$Label[matched[has_label]])
  }
  results <- list()
  failures <- list()
  models <- stats::setNames(vector("list", length(vars_Features)), vars_Features)
  coverage <- list()
  included <- rep(FALSE, nrow(data))
  input_rows <- if (profile == "wide") rep(seq_len(nrow(data)), each = length(feature_vars)) else seq_len(nrow(data))
  for (feature in vars_Features) {
    df_Feature <- df_Long[df_Long$.Feature == feature, , drop = FALSE]
    observed <- !df_Feature$.Unassayed & is.finite(df_Feature$.Value)
    usable <- observed
    for (name in c(model_group, covariates)) {
      x <- df_Feature[[name]]
      usable <- usable & if (is.numeric(x)) is.finite(x) else !is.na(x) & nzchar(trimws(as.character(x)))
    }
    df_Model <- df_Feature[usable, , drop = FALSE]
    n_participants <- dplyr::n_distinct(df_Model[[model_id]])
    n_measurements <- nrow(df_Model)
    n_times <- dplyr::n_distinct(df_Model[[model_time]])
    eligible <- n_participants >= min_participants && n_measurements >= min_measurements && n_times >= 2L
    coverage[[feature]] <- data.frame(Variable = feature, DisplayLabel = unname(labels[[feature]]), Participants = n_participants,
      Measurements = n_measurements, Observed = sum(observed), ExcludedModelRows = sum(observed & !usable), Timepoints = n_times, Eligible = eligible,
      NUnassayed = sum(df_Feature$.Unassayed), NAssayedMissing = sum(!df_Feature$.Unassayed & !is.finite(df_Feature$.Value)))
    if (!eligible) {
      failures[[feature]] <- data.frame(Variable = feature, NParticipants = n_participants, NMeasurements = n_measurements, Status = "sparse", Note = "Insufficient observed participant, measurement, or time-point coverage.")
      next
    }
    if (profile == "long") {
      df_Model[[model_id]] <- factor(df_Model[[model_id]])
      if (!is.null(model_group)) {
        df_Model[[model_group]] <- factor(df_Model[[model_group]])
        if (nlevels(df_Model[[model_group]]) < 2L) {
          failures[[feature]] <- data.frame(Variable = feature, NParticipants = n_participants, NMeasurements = n_measurements, Status = "invalid_group", Note = "Fewer than two clinical groups observed.")
          next
        }
      }
    }
    terms <- ScidrQuoteFormulaNames(model_time)
    if (!is.null(model_group)) terms <- c(terms, ScidrQuoteFormulaNames(model_group), paste0(ScidrQuoteFormulaNames(model_time), ":", ScidrQuoteFormulaNames(model_group)))
    terms <- c(terms, ScidrQuoteFormulaNames(covariates))
    model_formula <- stats::as.formula(paste(".Value ~", paste(terms, collapse = " + "), "+ (1 |", ScidrQuoteFormulaNames(model_id), ")"))
    diagnostic <- new.env(parent = emptyenv())
    diagnostic$warnings <- character()
    fit <- tryCatch(withCallingHandlers(lmerTest::lmer(model_formula, data = df_Model, REML = reml), warning = function(w) {
      diagnostic$warnings <- c(diagnostic$warnings, conditionMessage(w))
    }), error = function(e) e)
    if (inherits(fit, "error")) {
      failures[[feature]] <- data.frame(Variable = feature, NParticipants = n_participants, NMeasurements = n_measurements, Status = "fit_error", Note = conditionMessage(fit))
      next
    }
    models[feature] <- list(fit)
    included[input_rows[df_Long$.Feature == feature][usable]] <- TRUE
    tab <- tryCatch(if (term_test == "coefficient") as.data.frame(summary(fit)$coefficients) else as.data.frame(stats::anova(fit, type = 3)), error = function(e) e)
    if (inherits(tab, "error")) {
      failures[[feature]] <- data.frame(Variable = feature, NParticipants = n_participants, NMeasurements = n_measurements, Status = "test_error", Note = conditionMessage(tab))
      next
    }
    p_column <- if (term_test == "coefficient") "Pr(>|t|)" else "Pr(>F)"
    if (!p_column %in% names(tab)) {
      failures[[feature]] <- data.frame(Variable = feature, NParticipants = n_participants, NMeasurements = n_measurements, Status = "test_error", Note = "Could not extract term test P-values.")
      next
    }
    singular <- lme4::isSingular(fit, tol = 1e-4)
    results[[feature]] <- data.frame(Variable = feature, DisplayLabel = unname(labels[[feature]]), Term = rownames(tab),
      Estimate = if (term_test == "coefficient") tab[["Estimate"]] else NA_real_,
      StdError = if (term_test == "coefficient") tab[["Std. Error"]] else NA_real_,
      FStatistic = if (term_test == "type3") tab[["F value"]] else NA_real_, PValue = tab[[p_column]],
      NParticipants = n_participants, NMeasurements = n_measurements, N = stats::nobs(fit),
      FirstTime = min(df_Model[[model_time]]), LastTime = max(df_Model[[model_time]]),
      ModelFormula = paste(deparse(model_formula), collapse = " "), Singular = singular,
      Status = if (singular) "singular" else "fit", Note = if (length(diagnostic$warnings)) paste(diagnostic$warnings, collapse = "; ") else NA_character_, row.names = NULL)
  }
  df_Results <- dplyr::bind_rows(results)
  if (nrow(df_Results)) {
    df_Results$FDR <- NA_real_
    df_Results$AdjustedPValue <- NA_real_
    for (indices in split(seq_len(nrow(df_Results)), df_Results$Term)) {
      p <- df_Results$PValue[indices]
      df_Results$FDR[indices] <- ComparisonAdjust(p, "BH")
      df_Results$AdjustedPValue[indices] <- ComparisonAdjust(p, adjust_method)
    }
  }
  test <- if (term_test == "coefficient") "Coefficient t-test" else "Type III F-test"
  df_Results$Test <- rep(test, nrow(df_Results))
  df_Coverage <- dplyr::bind_rows(coverage)
  df_Failures <- dplyr::bind_rows(failures)
  out <- list(Results = df_Results, Coverage = df_Coverage, Failures = df_Failures, Models = models,
    ModelData = df_Long, Metadata = list(Profile = profile, InputRows = nrow(data), ExcludedRows = which(!included), ParticipantID = model_id, REML = reml, TermTest = term_test, Test = test,
      FDRFamily = "Across fitted features within each term", AdjustMethod = adjust_method,
      UnassayedStatus = if (profile == "long") unassayed_status else NULL,
      MinParticipants = min_participants, MinMeasurements = min_measurements,
      Group = group_var, Covariates = covariates))
  out$Metadata$Participants <- length(unique(df_Long[[model_id]]))
  out$Metadata$Adjustment <- list(Method = adjust_method, Family = out$Metadata$FDRFamily)
  out$Diagnostics <- .InferenceDiagnostics(df_Coverage, df_Results, out$Metadata, df_Failures)
  out
}

#' @noRd
#' @export
AnalyzeLongitudinalFeatures <- function(...) {
  lifecycle::deprecate_soft("23.0.0", "AnalyzeLongitudinalFeatures()", "FitLongitudinalMixedModels()")
  FitLongitudinalMixedModels(...)
}
