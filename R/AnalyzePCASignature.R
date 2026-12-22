#' Analyze a feature-based PCA signature
#'
#' Fits the existing omics PCA, compares component scores between groups, and
#' fits one adjusted outcome model containing the selected component scores.
#' PCA fitting and score testing use the same input cohort; individual analyses
#' may use fewer rows when scores, outcomes, groups, or covariates are missing.
#' Feature selection in the same cohort makes subsequent inference exploratory.
#'
#' @param data Data frame, with one row per participant.
#' @param feature_vars Names of numeric features used to fit PCA.
#' @param id_var Unique, nonmissing participant identifier column.
#' @param group_var Group variable used to compare component scores.
#' @param reference,comparison Group values defining comparison minus reference.
#' @param outcome_var Outcome for the adjusted multivariable model.
#' @param component_vars Component score names, such as `c("RC1", "RC2")`.
#' @param covariates Optional adjustment variables.
#' @param selection_ids Optional identifiers of participants used to select
#'   features. If unknown, overlap and its interpretation are reported as unknown.
#' @param rotate PCA rotation, either `"varimax"` or `"none"`.
#' @param backend PCA backend passed to [CreatePCAObject()].
#' @param scale,center Scaling and centering choices for PCA.
#' @param MissingDataStrategy,ImputeMethod PCA missing-data choices.
#' @param numComponents Number of components to fit.
#' @param reference_levels Optional named reference level for the outcome model.
#' @return A list containing `PCA`, aligned `Scores`, `ComponentSummary`,
#'   `VarianceExplained`, `GroupComparisons`, `OutcomeModel`, and `Metadata`.
#'   Use [ProjectPCA()] with the returned `PCA` for independent projection.
#' @export
AnalyzePCASignature <- function(data, feature_vars, id_var, group_var, reference,
    comparison, outcome_var, component_vars, covariates = NULL,
    selection_ids = NULL, rotate = c("varimax", "none"),
    backend = c("prcomp", "irlba", "psych"), scale = TRUE, center = TRUE,
    MissingDataStrategy = c("complete_cases", "impute", "stop"),
    ImputeMethod = c("median", "missRanger"), numComponents = NULL,
    reference_levels = NULL) {
  rotate <- match.arg(rotate)
  backend <- match.arg(backend)
  MissingDataStrategy <- match.arg(MissingDataStrategy)
  ImputeMethod <- match.arg(ImputeMethod)
  if (!is.data.frame(data)) stop("data must be a data frame.")
  if (!is.character(id_var) || length(id_var) != 1L || !id_var %in% names(data)) stop("id_var must name one identifier column.")
  if (anyNA(data[[id_var]]) || anyDuplicated(data[[id_var]])) stop("Participant identifiers must be nonmissing and unique.")
  if (!is.character(component_vars) || !length(component_vars) || anyNA(component_vars) || anyDuplicated(component_vars)) stop("component_vars must contain unique component names.")
  pca <- CreatePCAObject(data = data, VarsToReduce = feature_vars, Mode = "omics",
    backend = backend, rotate = rotate, scale = scale, center = center,
    MissingDataStrategy = MissingDataStrategy, ImputeMethod = ImputeMethod,
    numComponents = numComponents)
  if (any(names(pca$Scores) %in% names(data))) stop("PCA score names conflict with input columns.")
  if (!all(component_vars %in% names(pca$Scores))) stop("Some requested components were not fitted.")
  df_Scores <- pca$CombinedData
  groups <- CompareFeatureGroups(df_Scores, component_vars, group_var, reference, comparison)
  outcome <- MultivariableRegressionTable(data = df_Scores, outcome_vars = outcome_var,
    predictor_vars = component_vars, covariates = covariates, Standardize = FALSE,
    MissingDataStrategy = "complete_cases", reference_levels = reference_levels)
  fit_rows <- which(stats::complete.cases(pca$Scores[, component_vars, drop = FALSE]))
  fit_ids <- as.character(data[[id_var]][fit_rows])
  overlap <- if (is.null(selection_ids)) NA_integer_ else length(intersect(fit_ids, as.character(selection_ids)))
  list(PCA = pca, Scores = df_Scores, ComponentSummary = ExtractPCAComponentSummary(pca),
    VarianceExplained = pca$pcaresults$Vaccounted, GroupComparisons = groups,
    OutcomeModel = outcome, Metadata = list(IDVariable = id_var, FittedRows = fit_rows,
      FittedIDs = fit_ids, SelectionOverlapN = overlap,
      Interpretation = if (is.na(overlap)) "Feature-selection participant overlap is unknown." else if (overlap > 0L) "Feature selection and signature testing overlap; interpret as exploratory." else "No overlap with supplied feature-selection identifiers.",
      Rotation = rotate, PCAInputN = nrow(data), PCAScoreN = length(fit_rows),
      ModelMissingData = "Complete cases for selected components, outcome, and covariates"))
}
