#' Compare continuous features between two independent groups
#'
#' Runs ordinary independent-sample t-tests, without the empirical Bayes
#' moderation used by [AnalyzeFeatureDifferentialAbundance()]. Effects are
#' comparison minus reference. Untestable features remain in the results.
#'
#' @param data Data frame containing the group and numeric feature variables.
#' @param feature_vars Character vector of feature variable names.
#' @param group_var Name of the two-level group variable.
#' @param reference,comparison Explicit group values defining effect direction.
#' @param var_equal Use the pooled-variance test instead of Welch's test.
#' @param conf_level Confidence level passed to [stats::t.test()].
#' @param p_adjust_method Method passed to [stats::p.adjust()].
#' @param family Use all requested features or only valid tests as the family.
#' @param p_threshold,adjusted_p_threshold Optional selection thresholds. When
#'   both are supplied, both must be satisfied.
#' @param inclusive Include values exactly equal to a supplied threshold.
#' @param Relabel Use attached variable labels for display.
#' @return A list with `Results` and `Metadata`, including test status and the
#'   multiple-testing family. Missing values are omitted separately by group.
#' @export
CompareFeatureGroups <- function(data, feature_vars, group_var, reference, comparison,
    var_equal = FALSE, conf_level = 0.95, p_adjust_method = "BH",
    family = c("requested", "valid"), p_threshold = NULL,
    adjusted_p_threshold = NULL, inclusive = TRUE, Relabel = TRUE) {
  family <- match.arg(family)
  if (!is.data.frame(data)) stop("data must be a data frame.")
  if (!is.character(feature_vars) || !length(feature_vars) || anyNA(feature_vars) || anyDuplicated(feature_vars)) stop("feature_vars must contain unique variable names.")
  if (!is.character(group_var) || length(group_var) != 1L || is.na(group_var)) stop("group_var must name one variable.")
  if (length(setdiff(c(feature_vars, group_var), names(data)))) stop("Some requested variables are missing from data.")
  if (length(reference) != 1L || length(comparison) != 1L || is.na(reference) || is.na(comparison) || as.character(reference) == as.character(comparison)) stop("reference and comparison must be distinct group values.")
  if (!all(vapply(data[feature_vars], is.numeric, logical(1)))) stop("All features must be numeric.")
  if (!is.logical(var_equal) || length(var_equal) != 1L || is.na(var_equal) || !is.logical(inclusive) || length(inclusive) != 1L || is.na(inclusive)) stop("var_equal and inclusive must be TRUE or FALSE.")
  if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) || conf_level <= 0 || conf_level >= 1) stop("conf_level must be between 0 and 1.")
  p_adjust_method <- match.arg(p_adjust_method, stats::p.adjust.methods)
  for (threshold in list(p_threshold, adjusted_p_threshold)) if (!is.null(threshold) && (!is.numeric(threshold) || length(threshold) != 1L || is.na(threshold) || threshold < 0 || threshold > 1)) stop("Thresholds must be NULL or numbers between 0 and 1.")
  groups <- as.character(data[[group_var]])
  observed_groups <- unique(groups[!is.na(groups)])
  if (any(!observed_groups %in% as.character(c(reference, comparison)))) stop("Observed groups must be reference or comparison.")
  labels <- ScidrDisplayLabels(data, feature_vars, Relabel)
  rows <- lapply(feature_vars, function(feature) {
    reference_values <- data[[feature]][!is.na(groups) & groups == as.character(reference)]
    comparison_values <- data[[feature]][!is.na(groups) & groups == as.character(comparison)]
    reference_values <- reference_values[is.finite(reference_values)]
    comparison_values <- comparison_values[is.finite(comparison_values)]
    fit <- tryCatch(stats::t.test(comparison_values, reference_values, var.equal = var_equal, conf.level = conf_level), error = function(e) e)
    valid <- !inherits(fit, "error") && is.finite(fit$p.value)
    data.frame(Feature = feature, FeatureLabel = unname(labels[[feature]]),
      NReference = length(reference_values), NComparison = length(comparison_values),
      MeanReference = if (length(reference_values)) mean(reference_values) else NA_real_,
      MeanComparison = if (length(comparison_values)) mean(comparison_values) else NA_real_,
      SDReference = if (length(reference_values) > 1L) sd(reference_values) else NA_real_,
      SDComparison = if (length(comparison_values) > 1L) sd(comparison_values) else NA_real_,
      Estimate = if (valid) unname(fit$estimate[1] - fit$estimate[2]) else NA_real_,
      ConfLow = if (valid) unname(fit$conf.int[1]) else NA_real_,
      ConfHigh = if (valid) unname(fit$conf.int[2]) else NA_real_,
      PValue = if (valid) fit$p.value else NA_real_,
      Status = if (valid) "tested" else "untestable",
      Reason = if (inherits(fit, "error")) conditionMessage(fit) else if (!valid) "Non-finite P-value" else NA_character_)
  })
  df_Results <- dplyr::bind_rows(rows)
  valid <- which(is.finite(df_Results$PValue))
  df_Results$PValueAdjusted <- NA_real_
  if (length(valid)) df_Results$PValueAdjusted[valid] <- stats::p.adjust(df_Results$PValue[valid], method = p_adjust_method, n = if (family == "requested") length(feature_vars) else length(valid))
  df_Results$Selected <- df_Results$Status == "tested"
  if (!is.null(p_threshold)) df_Results$Selected <- df_Results$Selected & if (inclusive) df_Results$PValue <= p_threshold else df_Results$PValue < p_threshold
  if (!is.null(adjusted_p_threshold)) df_Results$Selected <- df_Results$Selected & if (inclusive) df_Results$PValueAdjusted <= adjusted_p_threshold else df_Results$PValueAdjusted < adjusted_p_threshold
  df_Results$Selected[is.na(df_Results$Selected)] <- FALSE
  list(Results = df_Results, Metadata = list(Reference = as.character(reference), Comparison = as.character(comparison), Test = if (var_equal) "pooled t-test" else "Welch t-test", ConfidenceLevel = conf_level, PAdjustMethod = p_adjust_method, Family = family, Requested = length(feature_vars), Tested = length(valid), Untestable = length(feature_vars) - length(valid), MissingValues = "Non-finite feature values and missing groups omitted", Inclusive = inclusive, PThreshold = p_threshold, AdjustedPThreshold = adjusted_p_threshold))
}
