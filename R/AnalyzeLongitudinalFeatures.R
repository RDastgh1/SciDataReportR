#' Fit feature-wise longitudinal random-intercept models
#'
#' Fits one mixed model per feature using `lmerTest::lmer()`. The explicit
#' profiles reproduce the existing wide and long omics workflows: `"wide"`
#' uses observed nonmissing values, REML, and coefficient t-tests; `"long"`
#' excludes unassayed and non-finite values, uses maximum likelihood and Type
#' III F-tests, and requires at least two observed time points. P-values are
#' adjusted separately across features for each model term. Coverage counts
#' describe observed values before missing model covariates are dropped; `N`
#' reports the fitted model's sample size.
#'
#' @param data Input data frame, either one row per draw (wide) or one row per
#'   draw and feature (long).
#' @param participant_id,draw_id,time_var Names of participant, draw, and time columns.
#' @param profile `"wide"` or `"long"`, selecting the input and model contract.
#' @param feature_vars Numeric feature columns, required for `"wide"`.
#' @param feature_var,value_var Feature identifier and value columns, required for `"long"`.
#' @param group_var Optional categorical group variable for time-by-group interaction.
#' @param covariates Optional fixed-effect covariate column names.
#' @param assay_status Optional long-format assay-status column.
#' @param unassayed_status Status identifying unassayed measurements.
#' @param codebook Optional data frame with `Variable` and `Label` columns.
#' @param min_participants,min_measurements Minimum observed coverage.
#' @param adjust_method P-value adjustment method, applied independently per term.
#' @param reml Optional override for REML; `NULL` uses the profile default.
#' @param term_test Optional `"coefficient"` or `"type3"` override; `NULL` uses
#'   the profile default. Overrides may not reproduce the source package.
#' @return A list with `Results`, `Coverage`, `Failures`, `Models`, `ModelData`,
#'   and `Metadata`. `Status` and `Note` record model failures and singular fits.
#' @export
AnalyzeLongitudinalFeatures <- function(data, participant_id, draw_id, time_var,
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
  if (profile == "wide") {
    if (!is.character(feature_vars) || !length(feature_vars) || anyNA(feature_vars) || anyDuplicated(feature_vars)) stop("feature_vars must name unique feature columns.")
    vars_Required <- c(vars_Keys, feature_vars, group_var, covariates)
    if (any(!vars_Required %in% names(data))) stop("Requested columns are missing from data.")
    if (!is.numeric(data[[time_var]]) || anyDuplicated(data[c(participant_id, draw_id)])) stop("Wide input requires numeric time and unique participant-draw keys.")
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
    if (any(!vars_Required %in% names(data))) stop("Requested columns are missing from data.")
    df_Long <- data.frame(PatientID = as.character(data[[participant_id]]), DrawID = as.character(data[[draw_id]]),
      Time = suppressWarnings(as.numeric(data[[time_var]])), .Feature = as.character(data[[feature_var]]),
      .Value = suppressWarnings(as.numeric(data[[value_var]])), stringsAsFactors = FALSE)
    df_Long$Group <- if (is.null(group_var)) "All patients" else as.character(data[[group_var]])
    status <- if (is.null(assay_status)) rep("assayed", nrow(data)) else as.character(data[[assay_status]])
    status[is.na(status) | !nzchar(status)] <- "assayed"
    df_Long$.Unassayed <- tolower(status) == tolower(unassayed_status)
    if (length(covariates)) df_Long <- dplyr::bind_cols(df_Long, data[, covariates, drop = FALSE])
    if (any(is.na(df_Long$PatientID) | !nzchar(df_Long$PatientID)) || any(is.na(df_Long$DrawID) | !nzchar(df_Long$DrawID))) stop("Long input has missing participant or draw identifiers.")
    if (any(!is.finite(df_Long$Time)) || any(is.na(df_Long$.Feature) | !nzchar(df_Long$.Feature))) stop("Long input requires finite time and nonmissing feature identifiers.")
    if (anyDuplicated(df_Long[c("PatientID", "DrawID", ".Feature")])) stop("Duplicate participant-draw-feature keys.")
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
  for (feature in vars_Features) {
    df_Feature <- df_Long[df_Long$.Feature == feature, , drop = FALSE]
    observed <- if (profile == "wide") !is.na(df_Feature$.Value) else !df_Feature$.Unassayed & is.finite(df_Feature$.Value)
    df_Model <- df_Feature[observed, , drop = FALSE]
    n_participants <- dplyr::n_distinct(df_Model[[model_id]])
    n_measurements <- nrow(df_Model)
    n_times <- dplyr::n_distinct(df_Model[[model_time]])
    eligible <- n_participants >= min_participants && n_measurements >= min_measurements && (profile == "wide" || n_times >= 2L)
    coverage[[feature]] <- data.frame(Variable = feature, DisplayLabel = unname(labels[[feature]]), Participants = n_participants,
      Measurements = n_measurements, Timepoints = n_times, Eligible = eligible,
      NUnassayed = sum(df_Feature$.Unassayed), NAssayedMissing = sum(!df_Feature$.Unassayed & is.na(df_Feature$.Value)))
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
    for (indices in split(seq_len(nrow(df_Results)), df_Results$Term)) df_Results$FDR[indices] <- stats::p.adjust(df_Results$PValue[indices], method = adjust_method)
  }
  list(Results = df_Results, Coverage = dplyr::bind_rows(coverage), Failures = dplyr::bind_rows(failures), Models = models,
    ModelData = df_Long, Metadata = list(Profile = profile, REML = reml, TermTest = term_test,
      FDRFamily = "Across fitted features within each term", AdjustMethod = adjust_method,
      UnassayedStatus = if (profile == "long") unassayed_status else NULL,
      MinParticipants = min_participants, MinMeasurements = min_measurements,
      Group = group_var, Covariates = covariates))
}
