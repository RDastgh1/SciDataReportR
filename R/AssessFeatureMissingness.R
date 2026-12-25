#' Assess missingness in a wide feature matrix
#'
#' @description Count missing values for each feature and flag features above the
#' specified threshold. Use [PlotMissingData()] to see which participants
#' have missing measurements.
#'
#' @param data A data frame with samples in rows.
#' @param variables Character vector of numeric feature columns.
#'   Ordered factors selected here use level ranks (1, 2, 3, ...).
#' @param max_missing Numeric proportion above which a feature is flagged.
#' @param intensity_heuristic Logical. Whether to calculate the exploratory
#'   missingness-versus-sample-intensity correlation.
#' @param intensity_cutoff Minimum absolute correlation for an
#'   intensity-dependent flag.
#'
#' @return A list with a feature-level `summary` tibble and `plot`.
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' vars_Biomarkers <- c("AXL", "Adiponectin", "Apolipoprotein_A1")
#'
#' missingness <- AssessFeatureMissingness(df_All, variables = vars_Biomarkers)
#' missingness$summary

#' @export
#' @seealso [PlotMissingData()],
#'   [TransformFeatureMatrix()]
#' @param missing_threshold Deprecated. Use `max_missing`.
AssessFeatureMissingness <- function(
    data,
    variables = NULL,
    max_missing = 0.5,
    intensity_heuristic = TRUE,
    intensity_cutoff = 0.3,
    missing_threshold = lifecycle::deprecated()) {
  if (!missing(missing_threshold)) {
    if (!missing(max_missing)) stop("Supply only one of max_missing and missing_threshold.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "AssessFeatureMissingness(missing_threshold)", "AssessFeatureMissingness(max_missing)")
    max_missing <- missing_threshold
  }
  .ValidateProportion(max_missing, "max_missing", allow_zero = TRUE)


  data <- .ScoreOrdinals(data, variables)
  variables <- ValidateFeatureMatrix(data, variables)
  if (!is.numeric(intensity_cutoff) || length(intensity_cutoff) != 1 ||
      is.na(intensity_cutoff) || intensity_cutoff < 0 || intensity_cutoff > 1) {
    stop("`intensity_cutoff` must be a single value between 0 and 1.", call. = FALSE)
  }

  feature_mat <- as.matrix(data[variables])
  storage.mode(feature_mat) <- "double"
  na_indicator <- is.na(feature_mat)
  pct_missing <- colMeans(na_indicator) * 100
  n_samples <- nrow(feature_mat)
  intensity_correlation <- rep(NA_real_, length(variables))
  missingness_type <- rep(NA_character_, length(variables))
  note <- rep(NA_character_, length(variables))

  for (i in seq_along(variables)) {
    n_missing <- sum(na_indicator[, i])
    if (n_missing == 0) {
      missingness_type[i] <- "None"
      next
    }
    if (n_missing == n_samples) {
      note[i] <- "All values missing; mechanism cannot be assessed."
      next
    }
    if (!isTRUE(intensity_heuristic) || ncol(feature_mat) < 2) {
      next
    }

    other_intensity <- apply(feature_mat[, -i, drop = FALSE], 1, stats::median, na.rm = TRUE)
    indicator <- as.numeric(na_indicator[, i])
    if (stats::sd(indicator) == 0 || stats::sd(other_intensity, na.rm = TRUE) == 0 ||
        sum(is.finite(other_intensity)) < 3) {
      note[i] <- "Insufficient variation to compute the intensity heuristic."
      next
    }
    this_correlation <- suppressWarnings(stats::cor(
      indicator, other_intensity, method = "spearman", use = "pairwise.complete.obs"
    ))
    intensity_correlation[i] <- this_correlation
    missingness_type[i] <- if (!is.na(this_correlation) && this_correlation <= -abs(intensity_cutoff)) {
      "Intensity-dependent"
    } else {
      "Not intensity-dependent"
    }
  }

  list(
    summary = tibble::tibble(
      Variable = variables,
      PctMissing = round(unname(pct_missing), 3),
      IntensityCorrelation = round(intensity_correlation, 3),
      MissingnessType = missingness_type,
      Flagged = unname(colMeans(na_indicator) > max_missing),
      Note = note
    ),
    plot = PlotMissingData(data = data, variables = variables)
  )
}
