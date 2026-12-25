#' Assign new participants to an existing cluster solution
#'
#' @description Use a finalized model to assign new participants to clusters.
#' The original scaling, model parameters and cluster definitions are retained.
#' Check how well participants fit their assigned clusters and whether the
#' new cohort differs from the training cohort.
#'
#' @param object A finalized model from a `CreateClusterModel_*` function or
#'   a copy created with [Cluster_CreateShareableModel()].
#' @param data A data frame with one row per participant. Use the same units
#'   and factor levels as in training. For a model fitted to precomputed
#'   z-scores, supply scores calculated using the training means and SDs.
#' @param ... Additional options for the fitted method. The SOM + Mclust
#'   options below apply to [CreateClusterModel_SOM_MClust()] models.
#' @param novel_group_min_n Minimum number of unusual participants in a
#'   candidate group for SOM + Mclust.
#' @export
#' @param vars_cluster NULL uses training variable names. An unnamed character
#'   vector supplies data column names in training order. A named vector maps
#'   model variable names to data columns; unspecified variables retain their
#'   training names. Absent columns are detected automatically. Mapping is saved
#'   in Specification$projection$vars_cluster. Model-named scoring columns in
#'   the result contain the mapped values, including when names are swapped.
#' @param min_observed Minimum proportion of model variables observed per person
#'   (default 0.5). At least two variables are also required. People below either
#'   threshold remain `Not mapped (incomplete data)`.
#' @param missing_variables Deprecated in 21.38.0. Retained for one version;
#'   supplying it emits a message and does not change automatic masking.
#' @param mask_recovery_threshold Per-cluster reference recall required for
#'   recovery (default 0.8). Failed clusters set `Flag_UnreliableCluster`.
#'
#' @section Matching variables:
#' Column names can differ between cohorts. For example, if `CRP` was
#' called `CRP_mg_L` in the new data, use `vars_cluster = c(CRP = "CRP_mg_L")`.
#' This matches the names without converting units. For ordered factors
#' scored by rank, the fitted model matches the level names to training ranks.
#'
#' @section Handling missing variables:
#' A measurement may be missing for one participant or absent from the
#' entire cohort. The function uses the available measurements without
#' imputing the missing values. For a six-variable model, the default
#' `min_observed = 0.5` requires at least three measurements. Setting
#' `min_observed = 1` requires all six.
#'
#' Participants with too few measurements stay in the output with no
#' assignment. Infinite values and NaN also prevent assignment. If no
#' model variables are present, check the column names before projecting.
#'
#' For incomplete data, check `ProjectionFit$missingness$patterns` and
#' [Cluster_PlotMaskRecovery()]. A participant can have enough measurements
#' for assignment even when those measurements recover the cluster poorly.
#' Check `Flag_UnreliableCluster` in `DataWithClusters`.
#'
#' @section How participants are assigned:
#' * K-means uses the nearest training center. Hierarchical clustering
#'   and PAM use the nearest medoid, a representative training profile.
#' * Mixture and latent class models use the fitted class probabilities.
#' * PCA and MCA models first calculate component scores. Missing variables
#'   can make these scores less reliable.
#' * A self-organizing map (SOM) finds the closest node on the training map
#'   and uses the assignment rule selected during training.
#' * HDBSCAN uses the nearest training core and can classify a participant
#'   as noise (cluster 0).
#'
#' @section Evaluating the assignments:
#' Start with `DataWithClusters`. A participant may be close to two clusters
#' or far from every cluster. The first raises a question about membership.
#' The second raises a question about how well the model represents that
#' participant. A small `NoveltyP` indicates an unusual profile relative to
#' the training reference. It is not the probability of belonging to a cluster.
#'
#' @section Comparing cohorts:
#' Review `ProjectionFit$summary` and the available plots in `ProjectionFit$plots`.
#' In the novelty histogram, values near zero indicate participants with
#' unusually large distances. For SOM models, check `ProjectionFit$cohort_shift`
#' for differences in distance and node occupancy. Interpret cohort summaries
#' cautiously when projecting very few participants.
#'
#' @return A list with `DataWithClusters` (all input rows in their original
#'   order, cluster assignments and participant diagnostics) and
#'   `ProjectionFit` (summaries, plots and method-specific diagnostics).
#'   The available fields depend on the fitted model. See
#'   [cluster-projection-diagnostics] for the statistical methods. For
#'   models fitted without a SOM, see the output section of the fitting
#'   function, for example [CreateClusterModel_KMeans()].
#'
#' @seealso [Cluster_CreateShareableModel()],
#'   [Cluster_PrepareMask()],
#'   [Cluster_PlotMaskRecovery()],
#'   [Cluster_ExportProbabilities()]
Cluster_Project <- function(object, data, ..., vars_cluster = NULL, min_observed = 0.5) {
  supplied <- names(match.call(expand.dots = FALSE)$...)
  if ("novelty_alpha" %in% supplied) stop("novelty_alpha was removed; use unusual_alpha and outlier_alpha.", call. = FALSE)
  retired <- intersect(supplied, c("high_quantile", "high_distance_quantile", "high_dist_quantile",
    "far_distance_quantile", "low_prob_threshold", "confidence_threshold"))
  if (length(retired)) stop(paste(retired, collapse = ", "), " was removed; use unusual_alpha/outlier_alpha and the saved boundary thresholds.", call. = FALSE)
  method <- NULL
  for (class_name in class(object)) {
    method <- utils::getS3method("Cluster_Project", class_name, optional = TRUE)
    if (!is.null(method)) break
  }
  if (!is.null(method)) {
    supplied <- names(match.call(expand.dots = FALSE)$...)
    unknown <- setdiff(supplied, names(formals(method)))
    if (length(unknown)) stop("unused argument(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  UseMethod("Cluster_Project")
}

#' @export
Cluster_Project.default <- function(object, data, seed = 23492L, ...) {
  .ProjectClusterNoExtraArgs(...)

  stop(
    "object is not a supported finalized clustering model. Expected a Pipeline_* object returned by CreateClusterModel_*().",
    call. = FALSE
  )
}

# Methods take `...` to match the generic; any extra argument is a typo or a
# retired option, so stop rather than silently ignore it.
.ProjectClusterNoExtraArgs <- function(...) {
  # ...names()/...length() read the call without evaluating the arguments
  if (...length()) {
    extra <- ...names()
    if (is.null(extra)) extra <- rep("", ...length())
    extra[extra == ""] <- "<unnamed>"
    stop("unused argument(s): ", paste(extra, collapse = ", "), call. = FALSE)
  }
  invisible(NULL)
}
