.ValidateHierarchicalSettings <- function(linkage, distance, ks, n) {
  linkage <- match.arg(linkage, c("ward.D2", "average", "complete", "single"))
  distance <- match.arg(distance, c("euclidean", "manhattan"))
  if (linkage == "ward.D2" && distance != "euclidean") {
    stop("Ward linkage requires Euclidean distance.", call. = FALSE)
  }
  if (!is.numeric(ks) || !length(ks) || anyNA(ks) ||
      any(!is.finite(ks)) || any(ks != floor(ks)) ||
      any(ks < 2L | ks >= n)) {
    stop("Cluster counts must be integers between 2 and the number of complete rows/nodes minus 1.",
      call. = FALSE)
  }
  list(linkage = linkage, distance = distance, ks = unique(as.integer(ks)))
}

# A single distance object and tree serve every candidate cut. Medoids are
# actual training profiles; they define an explicit frozen projection rule.
.FitHierarchicalCuts <- function(X, ks, linkage, distance) {
  settings <- .ValidateHierarchicalSettings(linkage, distance, ks, nrow(X))
  if (any(!is.finite(X))) stop("Clustering inputs must be finite after preprocessing.")
  distances <- stats::dist(X, method = settings$distance)
  tree <- stats::hclust(distances, method = settings$linkage)
  distance_matrix <- as.matrix(distances)
  fits <- lapply(settings$ks, function(k) {
    cluster <- unname(stats::cutree(tree, k = k))
    groups <- split(seq_len(nrow(X)), cluster)
    medoid_rows <- vapply(groups, function(rows) {
      rows[[which.min(rowSums(distance_matrix[rows, rows, drop = FALSE]))]]
    }, integer(1))
    centers <- do.call(rbind, lapply(groups, function(rows) colMeans(X[rows, , drop = FALSE])))
    within_ss <- sum(vapply(groups, function(rows) {
      sum(sweep(X[rows, , drop = FALSE], 2L, colMeans(X[rows, , drop = FALSE]), "-")^2)
    }, numeric(1)))
    total_ss <- sum(sweep(X, 2L, colMeans(X), "-")^2)
    silhouette <- cluster::silhouette(cluster, distances)
    list(cluster = cluster, medoid_rows = medoid_rows,
      medoids = X[medoid_rows, , drop = FALSE], centers = centers,
      silhouette = silhouette,
      row = dplyr::tibble(Classes = k, Silhouette = mean(silhouette[, "sil_width"]),
        WSS = if (distance == "euclidean") within_ss else NA_real_,
        CalinskiHarabasz = if (distance == "euclidean" && within_ss > 0) {
          ((total_ss - within_ss) / (k - 1L)) / (within_ss / (nrow(X) - k))
        } else NA_real_,
        MinClusterN = min(lengths(groups)),
        SizeBalance = min(lengths(groups)) / max(lengths(groups))))
  })
  list(tree = tree, fits = fits, rows = dplyr::bind_rows(lapply(fits, `[[`, "row")),
    settings = settings)
}

.HierarchicalMedoidDistances <- function(X, medoids, distance) {
  result <- matrix(NA_real_, nrow(X), nrow(medoids))
  for (cluster_index in seq_len(nrow(medoids))) {
    differences <- sweep(X, 2L, medoids[cluster_index, ], "-")
    result[, cluster_index] <- if (distance == "euclidean") {
      sqrt(rowSums(differences^2))
    } else rowSums(abs(differences))
  }
  result
}

.HierarchicalAssignmentFit <- function(X, medoids, distance, assigned = NULL) {
  distances <- .HierarchicalMedoidDistances(X, medoids, distance)
  nearest <- max.col(-distances, ties.method = "first")
  if (is.null(assigned)) assigned <- nearest
  own <- distances[cbind(seq_len(nrow(X)), assigned)]
  other <- distances
  other[cbind(seq_len(nrow(X)), assigned)] <- Inf
  alternative <- apply(other, 1L, min)
  # A negative training margin is meaningful: the dendrogram assigned this
  # participant to a different group than nearest-medoid projection would.
  dplyr::tibble(DistanceToMedoid = own,
    AssignmentMargin = alternative - own,
    NearestMedoidCluster = nearest,
    Flag_ProjectionDisagreement = nearest != assigned)
}

.HierarchicalDendrogram <- function(tree, cluster) {
  dendrogram <- stats::as.dendrogram(tree)
  segments <- list()
  leaf <- 0L
  Traverse <- function(branch) {
    if (stats::is.leaf(branch)) {
      leaf <<- leaf + 1L
      return(c(x = leaf, y = 0))
    }
    children <- lapply(branch, Traverse)
    parent <- c(x = mean(vapply(children, `[[`, numeric(1), "x")),
      y = attr(branch, "height"))
    for (child in children) {
      segments[[length(segments) + 1L]] <<- data.frame(
        x = c(child[["x"]], child[["x"]]),
        y = c(child[["y"]], parent[["y"]]),
        xend = c(child[["x"]], parent[["x"]]),
        yend = c(parent[["y"]], parent[["y"]]))
    }
    parent
  }
  Traverse(dendrogram)
  df_Leaves <- data.frame(x = seq_along(tree$order), y = 0,
    Cluster = factor(cluster[tree$order]))
  ggplot2::ggplot(dplyr::bind_rows(segments)) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$x, y = .data$y,
      xend = .data$xend, yend = .data$yend), linewidth = 0.3) +
    ggplot2::geom_point(data = df_Leaves,
      ggplot2::aes(x = .data$x, y = .data$y, color = .data$Cluster), size = 1.5) +
    ggplot2::theme_bw() + ggplot2::labs(x = "Dendrogram order", y = "Merge height")
}

.HierarchicalReview <- function(rows) {
  .ClusterAHP(rows,
    higher = c("Silhouette", "CalinskiHarabasz", "MinClusterN", "SizeBalance",
      "ReproducibilityScore"), setting = "Hierarchical cluster count")
}

.HierarchicalSelected <- function(rows) {
  recommended <- which(rows$Recommended)
  if (length(recommended)) recommended[[1]] else which.max(rows$Silhouette)
}

.HierarchicalPlots <- function(fitted, selected, rows, variable_labels, scale_label) {
  best <- fitted$fits[[selected]]
  .DropNullPlots(list(
    dendrogram = .HierarchicalDendrogram(fitted$tree, best$cluster),
    silhouette = Cluster_PlotSilhouette(best$silhouette, title = NULL),
    silhouette_by_k = .ClusterCandidateCurve(rows, "Silhouette", "", "Average silhouette width"),
    calinski_harabasz = .ClusterCandidateCurve(rows, "CalinskiHarabasz", ""),
    centre_heatmap = PlotGroupHeatmap(best$centers, variable_labels, "", scale_label, group_label = "Cluster"),
    centre_profile = PlotGroupProfiles(best$centers, variable_labels, "", scale_label, group_label = "Cluster")))
}

#' Perform hierarchical clustering
#'
#' @description Perform hierarchical clustering using continuous variables. Each merge joins two
#'   groups in the dendrogram.
#'
#' @section Data requirements:
#' Name ordered factors explicitly in `variables` to include them. The model uses
#' their level ranks and applies the same ranks to new participants.
#'
#' Use one row per participant and one numeric column per measurement. Standardize
#'   measurements recorded in different units.
#'
#' @section Choosing the number of clusters:
#' Use `method = "exploratory"` to compare cluster counts in `k_range`. Use `method =
#'   "finalize"` with `final_k` to fit the selected solution.
#'
#' @section Evaluating cluster quality:
#' Compare the dendrogram cuts, cluster sizes and average silhouette widths. Use
#'   `stability_resamples` to assess how often the groups recur in subsamples.
#'
#' @section Assigning new participants:
#' Pass the fitted model and the new data to [Cluster_Project()]. Hierarchical
#'   clustering has no built-in prediction rule. Each new participant is assigned to
#'   the closest training medoid. The medoid is the participant with the smallest total
#'   distance to the other members of that cluster.
#'
#' @section Limitations:
#' The nearest medoid can give a different assignment from cutting the original tree.
#'   The linkage and distance measure also affect the solution.
#'
#' @param data Data frame containing numeric clustering variables.
#' @param variables Character vector of clustering variables.
#' @param method Either `"exploratory"` or `"finalize"`.
#' @param k_range Candidate cluster counts in exploratory mode.
#' @param final_k Explicit cluster count in finalize mode.
#' @param linkage Agglomeration linkage: `"ward.D2"` (default), `"average"`,
#'   `"complete"`, or `"single"`.
#' @param distance `"euclidean"` (default) or `"manhattan"`. Ward linkage
#'   requires Euclidean distance.
#' @param ZScoreType Frozen numeric preprocessing; defaults to center and scale.
#' @param ClusterVariableName Name of the appended cluster column.
#' @param stability_resamples Number of full-pipeline 90% participant subsample refits.
#' @param seed Root seed, default 23492L. Participant subsampling uses seed + 1,
#'   modulo the largest R integer; derived seeds are in Specification$seeds.
#' @param stability_progress Whether to print stability progress.
#' @param stability_cores Worker count, or `NULL` for the shared memory-aware policy.
#' @inheritSection cluster-stability-output Stability output
#' @return A `Pipeline_Hierarchical` object with `ModelInfo`,
#'   `ModelInfo_Hierarchical`, `fit_plot`, `Preprocessing`, `Specification`,
#'   and `Stability`. `ModelInfo` contains the tree, fit table, medoids,
#'   silhouette, profile plots, dendrogram, and frozen distance diagnostics.
#'   Finalized models also contain `DataWithClusters` and `ModelFit`.
#'   `ModelFit` holds distances and margins, not posterior probabilities.
#' @details Training labels always come from the dendrogram cut. Training
#'   `AssignmentMargin` compares the assigned medoid against the closest other
#'   medoid and can be negative. `Flag_ProjectionDisagreement` identifies cases
#'   whose nearest medoid differs from their dendrogram label. Projection uses
#'   frozen scaling and medoids; fit flags use the frozen training distance
#'   reference. These are descriptive triage measures, not calibrated tests of
#'   cluster membership or novelty. Pairwise training distances require
#'   quadratic memory in the number of complete participants.
#'
#' @references
#' `stats::hclust()` performs hierarchical clustering. Silhouette widths use
#' `cluster::silhouette()`.
#'
#' R Core Team (2026). R: A Language and Environment for Statistical
#' Computing. R Foundation for Statistical Computing, Vienna, Austria.
#'
#' Maechler M, Rousseeuw P, Struyf A, Hubert M, Hornik K (2026). cluster:
#' Cluster Analysis Basics and Extensions. R package version 2.1.8.2.
#' \doi{10.32614/CRAN.package.cluster}
#'
#' @inheritSection cluster-native-output Native output scheme
#' @param k Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
#' @export
#' @param crossfit_folds Balanced held-out novelty folds (default 5L). Only the
#'   selected returned model is calibrated; each fold refits the finalized
#'   specification and preprocessing without re-selection. Candidate, stability
#'   and benchmark refits do not recursively calibrate.
#' @seealso [Cluster_Project()],
#'   [Cluster_CompareModels()],
#'   [Cluster_CompareMethodStability()]
CreateClusterModel_Hierarchical <- function (data, variables = NULL, method = c("exploratory", "finalize"), k_range = 2:10, final_k = NULL,
    linkage = "ward.D2", distance = "euclidean", ZScoreType = NULL, ClusterVariableName = "Cluster",
    stability_resamples = 0L, seed = 23492L, stability_progress = FALSE, stability_cores = NULL,
    k = NULL, crossfit_folds = 5L)
.ClusterRunModel(match.call(expand.dots = FALSE), .CreateClusterModel_Hierarchical, environment())

.CreateClusterModel_Hierarchical <- function(data, variables = NULL,
    method = c("exploratory", "finalize"), k_range = 2:10, final_k = NULL,
    linkage = "ward.D2", distance = "euclidean", ZScoreType = NULL,
    ClusterVariableName = "Cluster", stability_resamples = 0L,
    seed_stability = 23492L, stability_progress = FALSE, stability_cores = NULL) {
  supplied <- list(k_range = !missing(k_range), final_k = !missing(final_k))
  method <- .ClusterMethod(method)
  .ValidateClusterLifecycle(method, supplied["k_range"], supplied["final_k"])
  if (method == "finalize" && is.null(final_k)) stop("final_k is required for method = 'finalize'.")
  if (method == "finalize" && length(final_k) != 1L) stop("final_k must be a single integer.")
  stability_resamples <- .ValidateClusterStability(
    stability_resamples, seed_stability, stability_progress, stability_cores)
  scaling <- .ResolveNumericClusterScaling(ZScoreType)
  prep <- .PrepareClusterNumeric(data, variables, scaling)
  X <- prep$X[prep$complete_rows, , drop = FALSE]
  ks <- if (method == "finalize") final_k else k_range
  fitted <- .FitHierarchicalCuts(X, ks, linkage, distance)
  rows <- fitted$rows
  Stability <- NULL
  if (stability_resamples > 0L) {
    stabilities <- lapply(seq_along(fitted$fits), function(i) {
      k <- fitted$settings$ks[[i]]
      reference <- rep(NA_integer_, nrow(prep$data))
      reference[prep$complete_rows] <- fitted$fits[[i]]$cluster
      .ClusterSubsampleStability(prep$data, reference, function(boot, model_seed) {
        refitted <- .CreateClusterModel_Hierarchical(boot, prep$variables,
          method = "finalize", final_k = k, linkage = linkage, distance = distance,
          ZScoreType = scaling, stability_resamples = 0L)
        dplyr::select(refitted$DataWithClusters, dplyr::all_of(c(".row_id", "Cluster")))
      }, stability_resamples, seed_stability + k, list(Classes = k),
      progress = stability_progress, stability_cores = stability_cores,
      memory_method = "hierarchical", memory_variables = prep$variables)
    })
    rows <- dplyr::left_join(rows,
      dplyr::bind_rows(lapply(stabilities, `[[`, "summary")), by = "Classes")
    Stability <- .CombineClusterStabilities(stabilities, stability_resamples, seed_stability)
    Stability$plots <- .ClusterStabilityPlots(Stability)
  }
  review <- .HierarchicalReview(rows)
  rows <- review$fit_table
  selected <- .HierarchicalSelected(rows)
  best <- fitted$fits[[selected]]
  df_Fit <- .HierarchicalAssignmentFit(X, best$medoids, distance, best$cluster)
  individual <- df_Fit[rep(NA_integer_, nrow(prep$data)), , drop = FALSE]
  individual[prep$complete_rows, ] <- df_Fit
  labels <- vapply(prep$variables, function(v) .ClusterVariableLabel(prep$data, v), character(1))
  ModelInfo <- list(hclust_model = fitted$tree, fit_table = rows, AHP = review$AHP,
    final_k = length(best$medoid_rows), linkage = linkage, distance = distance,
    medoids = best$medoids, medoid_row_ids = prep$data$.row_id[prep$complete_rows][best$medoid_rows],
    centers = best$centers, silhouette = best$silhouette,
    ReviewSpace = .ClusterReviewSpace(X))
  base <- .ClusterOutput(prep, best$cluster, ClusterVariableName, individual, ModelInfo, Stability)
  ModelInfo$FitDiagnostics <- .ClusterFitDiagnostics(
    base$DataWithClusters, "DistanceToMedoid", "Distance to assigned medoid")
  ModelInfo$FitDiagnostics$projection_agreement <- mean(!df_Fit$Flag_ProjectionDisagreement)
  ModelInfo$FitDiagnostics$training_distances <- df_Fit$DistanceToMedoid
  ModelInfo$plots <- .HierarchicalPlots(fitted, selected, rows, labels, .ClusterCentreScaleLabel(scaling))
  ModelInfo$plots$profiles <- PlotGroupBoxplot(dplyr::mutate(base$DataWithClusters, dplyr::across(dplyr::all_of(ClusterVariableName), factor)), ClusterVariableName, prep$variables)
  base$ModelInfo <- ModelInfo
  base$ModelFit <- .ClusterModelFit(base$DataWithClusters, "AssignmentMargin",
    "Distance margin to the closest other medoid", bounded = FALSE)
  out <- c(list(method = method, vars_used = prep$variables,
    ClusterVariableName = ClusterVariableName,
    Preprocessing = list(ZScoreType = scaling, Scaling = scaling, ZScoreObject = prep$ZScoreObject),
    fit_plot = Cluster_PlotFitReview(rows)), base)
  out$ModelInfo_Hierarchical <- ModelInfo
  out$Specification <- .ClusterSpecification("Hierarchical", prep$variables,
    list(seed_stability = seed_stability), out$Preprocessing,
    dplyr::select(rows, "Classes"),
    list(k = ModelInfo$final_k, linkage = linkage, distance = distance), prep$complete_rows,
    list(projection = "nearest frozen training medoid; approximate assignment"))
  out$Specification$stability <- if (is.null(Stability)) NULL else Stability$settings
  out$Specification$support$training_ranges <- dplyr::tibble(
    Variable = prep$variables,
    Minimum = vapply(prep$data[prep$variables], function(x) {
      if (any(is.finite(x))) min(x[is.finite(x)]) else NA_real_
    }, numeric(1)),
    Maximum = vapply(prep$data[prep$variables], function(x) {
      if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
    }, numeric(1)))
  if (method == "exploratory") {
  }
  class(out) <- c("Pipeline_Hierarchical", class(out))
  out
}

#' @noRd
#' @export
Cluster_Project.Pipeline_Hierarchical <- function (object, data, ClusterVariableName = object$ClusterVariableName, seed = 23492L, unusual_alpha = 0.01, outlier_alpha = 0.001, missing_variables = NULL, mask_recovery_threshold = 0.8, vars_cluster = NULL, min_observed = 0.5, ...) {
  .ProjectClusterNoExtraArgs(...)
  .ClusterRunProjection(match.call(expand.dots = FALSE), .ProjectCluster.Pipeline_Hierarchical, environment())
}

.ProjectCluster.Pipeline_Hierarchical <- function(object, data,
    ClusterVariableName = object$ClusterVariableName, ...) {
  prep <- .ProjectClusterNumeric(object, data)
  X <- prep$X[prep$complete_rows, , drop = FALSE]
  if (any(!is.finite(X))) stop("Projection inputs must be finite after preprocessing.")
  individual <- dplyr::tibble(DistanceToMedoid = rep(NA_real_, nrow(prep$data)),
    AssignmentMargin = rep(NA_real_, nrow(prep$data)),
    NearestMedoidCluster = rep(NA_integer_, nrow(prep$data)),
    Flag_ProjectionDisagreement = rep(NA, nrow(prep$data)))
  if (nrow(X)) individual[prep$complete_rows, ] <- .HierarchicalAssignmentFit(
    X, object$ModelInfo$medoids, object$ModelInfo$distance)
  # There is no dendrogram label for a new case against which to compare.
  individual$Flag_ProjectionDisagreement <- NA
  cluster <- individual$NearestMedoidCluster
  base <- .ClusterOutput(prep, cluster[prep$complete_rows], ClusterVariableName,
    individual, object$ModelInfo)
  fit <- .ClusterProjectionFit(base$DataWithClusters,
    object$ModelInfo$FitDiagnostics$distance_reference,
    "DistanceToMedoid", "Distance to assigned medoid",
    confidence_var = "AssignmentMargin")
  fit$policy$assignment <- "nearest frozen training medoid; approximate assignment"
  fit$policy$margin <- "distance to nearest other medoid minus assigned-medoid distance; not a probability"
  fit$policy$training_projection_agreement <- object$ModelInfo$FitDiagnostics$projection_agreement
  training_distances <- object$ModelInfo$FitDiagnostics$training_distances
  fit$individual$DistancePercentileTrain <- vapply(individual$DistanceToMedoid, function(x) {
    if (is.finite(x)) mean(training_distances <= x) else NA_real_
  }, numeric(1))
  ranges <- object$Specification$support$training_ranges
  fit$out_of_support <- dplyr::bind_rows(lapply(seq_len(nrow(ranges)), function(i) {
    values <- prep$data[[ranges$Variable[[i]]]]
    dplyr::tibble(Variable = ranges$Variable[[i]],
      Label = .ClusterVariableLabel(prep$data, ranges$Variable[[i]]),
      TrainingMinimum = ranges$Minimum[[i]], TrainingMaximum = ranges$Maximum[[i]],
      BelowTrainingRange = sum(values < ranges$Minimum[[i]], na.rm = TRUE),
      AboveTrainingRange = sum(values > ranges$Maximum[[i]], na.rm = TRUE))
  })) %>% dplyr::filter(.data$BelowTrainingRange > 0 | .data$AboveTrainingRange > 0)
  fit$plots$separation_map <- .ClusterSeparationMap(object$ModelInfo$ReviewSpace,
    X, cluster[prep$complete_rows], object$ModelInfo$medoids, prefix = "Projected")
  base$ModelFit <- .ClusterModelFit(fit$individual, "AssignmentMargin",
    "Distance margin to the closest other medoid", prefix = "Projected", bounded = FALSE)
  out <- c(list(vars_used = object$vars_used, ClusterVariableName = ClusterVariableName,
    Preprocessing = object$Specification$preprocessing, Specification = object$Specification,
    ProjectionFit = fit), base)
  out$ModelInfo_Hierarchical <- object$ModelInfo
  class(out) <- c("Project_Hierarchical", class(out))
  out
}

#' Fit hierarchical clusters on a frozen self-organizing map
#'
#' @description Fit a self-organizing map (SOM), then group its nodes using hierarchical
#'   clustering of the node profiles.
#'
#' @section Data requirements:
#' Name ordered factors explicitly in `variables` to include them. The model uses
#' their level ranks and applies the same ranks to new participants.
#'
#' Use one row per participant and numeric columns on comparable scales. Check the
#'   number of complete rows available to train the map.
#'
#' @section Choosing the number of clusters:
#' Use `method = "exploratory"` to compare cluster counts in `k_range`. Use `method =
#'   "finalize"` with `final_k` to fit the selected solution.
#'
#' @section Evaluating cluster quality:
#' Inspect the dendrogram and compare participant counts and node counts at different
#'   cuts. Use `stability_resamples` to assess how often the groups recur in
#'   subsamples.
#'
#' @section Assigning new participants:
#' Pass the fitted model and the new data to [Cluster_Project()]. Find each
#'   participant’s best-matching node on the training map and use its saved cluster
#'   assignment.
#'
#' @section Limitations:
#' The tree weights each node equally. A small branch may represent many
#'   participants.
#'
#' @inheritParams CreateClusterModel_Hierarchical
#' @param seed Root SOM seed (default 23492L); cross-fit and stability use seed + 2 and seed + 1. Derived seeds are stored in Specification.
#' @param ... Additional SOM controls passed to [CreateClusterModel_SOM_MClust()],
#'   including `som_xdim`, `som_ydim`, `som_epochs`, `ZScoreType`, and `Relabel`.
#'   Assignment is always hard and node weighting is always uniform. Unknown
#'   forwarded argument names error.
#' @inheritSection cluster-stability-output Stability output
#' @return A `Pipeline_SOM_Hierarchical` object with the shared SOM outputs,
#'   `ModelInfo_Hierarchical`, and `ModelInfo` containing the node dendrogram,
#'   candidate fit table, medoids, profiles, silhouette, and cluster sizes.
#'   Candidate `MinClusterN` counts nodes; `MinParticipantN` counts people.
#'   `cluster_sizes` reports both for the selected cut, including empty nodes.
#'   Finalized objects retain `DataWithClusters`, `ModelFit`, and SOM distance
#'   diagnostics. Probability fields inherited from the SOM infrastructure are
#'   missing because hierarchical clustering has no posterior probabilities.
#' @details Node occupancy is reported, not used to weight the dendrogram.
#'   Stability refits scaling, the SOM, and the dendrogram on 90% participant
#'   subsamples using the reference grid dimensions. It compares sampled
#'   participant assignments. Stability accompanies the initial candidate
#'   recommendation without changing the selected node labels after map assembly.
#'   Projection retains frozen-map distance percentiles,
#'   high-distance flags, range checks, residuals, and cohort summaries. Node
#'   medoid margins describe node separation, not participant probabilities.
#'
#' @references
#' The model uses `kohonen::supersom()` for the map and `stats::hclust()`
#' for clustering. Silhouette widths use `cluster::silhouette()`.
#'
#' Wehrens R, Kruisselbrink J (2018). Flexible Self-Organizing Maps in
#' kohonen 3.0. Journal of Statistical Software, 87(7), 1-18.
#' \doi{10.18637/jss.v087.i07}
#'
#' R Core Team (2026). R: A Language and Environment for Statistical
#' Computing. R Foundation for Statistical Computing, Vienna, Austria.
#'
#' Maechler M, Rousseeuw P, Struyf A, Hubert M, Hornik K (2026). cluster:
#' Cluster Analysis Basics and Extensions. R package version 2.1.8.2.
#' \doi{10.32614/CRAN.package.cluster}
#'
#' @inheritParams CreateClusterModel_SOM_MClust
#' @export
#' @seealso [Cluster_Project()],
#'   [Cluster_CompareModels()],
#'   [Cluster_CompareMethodStability()]
CreateClusterModel_SOM_Hierarchical <- function (data, variables = NULL, method = c("exploratory", "finalize"), k_range = 2:10, final_k = NULL,
    linkage = "ward.D2", distance = "euclidean", ClusterVariableName = "Cluster", seed = 23492L,
    som_xdim = NULL, som_ydim = NULL, map_from = NULL, grid_screen_args = list(),
    stability_resamples = 0L, stability_progress = FALSE, stability_cores = NULL,
    ...)
.ClusterRunModel(match.call(expand.dots = FALSE), .CreateClusterModel_SOM_Hierarchical, environment())

.CreateClusterModel_SOM_Hierarchical <- function(data, variables = NULL,
    method = c("exploratory", "finalize"), k_range = 2:10, final_k = NULL,
    linkage = "ward.D2", distance = "euclidean",
    ClusterVariableName = "Cluster", seed_som = 23492L,
    stability_resamples = 0L, seed_stability = seed_som + 1L,
    stability_progress = FALSE, stability_cores = NULL, ...) {
  supplied <- list(k_range = !missing(k_range), final_k = !missing(final_k))
  method <- .ClusterMethod(method)
  .ValidateClusterLifecycle(method, supplied["k_range"], supplied["final_k"])
  if (method == "finalize" && is.null(final_k)) stop("final_k is required for method = 'finalize'.")
  if (method == "finalize" && length(final_k) != 1L) stop("final_k must be a single integer.")
  stability_resamples <- .ValidateClusterStability(
    stability_resamples, seed_stability, stability_progress, stability_cores)
  som_args <- list(...)
  if (any(c("assignment", "node_weighting", ".NodeClusterFn", ".CandidatePairs",
      "seed_mixture", "models", "final_model", "stability_seed", "stability_type",
      "stability_fractions") %in% names(som_args))) {
    stop("Supply only SOM preprocessing/map controls in ...; assignment, node weighting, mixture, and stability controls are managed by this workflow.")
  }
  fitted <- NULL
  review <- NULL
  selected <- NULL
  ClusterSOMNodes <- function(codes) {
    fitted <<- .FitHierarchicalCuts(codes,
      if (method == "finalize") final_k else k_range, linkage, distance)
    review <<- .HierarchicalReview(fitted$rows)
    selected <<- .HierarchicalSelected(review$fit_table)
    list(node_cluster = fitted$fits[[selected]]$cluster,
      fit_table = review$fit_table, ahp_best_row = review$AHP$ahp_best_row,
      recommendation = review$AHP$recommendation,
      best_fit_name = paste0("hierarchical_k_", fitted$settings$ks[[selected]]),
      fit_plot = Cluster_PlotFitReview(review$fit_table))
  }
  som <- do.call(.CreateClusterModel_SOM_MClust, c(list(
    data = data, variables = variables, method = "exploratory",
    k_range = if (method == "finalize") final_k else k_range,
    ClusterVariableName = ClusterVariableName, seed_som = seed_som,
    assignment = "hard", node_weighting = "uniform", stability_resamples = 0L,
    .NodeClusterFn = ClusterSOMNodes), som_args))
  best <- fitted$fits[[selected]]
  occupancy <- tabulate(som$DataWithClusters$SOM_Node, nrow(som$ModelInfo_SOM$som_codes))
  som$ModelFit$node$NodeN <- occupancy
  rows <- review$fit_table
  rows$MinParticipantN <- vapply(fitted$fits, function(fit) {
    min(vapply(split(occupancy, fit$cluster), sum, numeric(1)))
  }, numeric(1))
  Stability <- NULL
  if (stability_resamples > 0L) {
    refit_args <- som_args
    refit_args$.compute_crossfit <- FALSE
    refit_args$map_from <- NULL
    refit_args$som_xdim <- som$Specification$preprocessing$SOM$som_xdim_used
    refit_args$som_ydim <- som$Specification$preprocessing$SOM$som_ydim_used
    stabilities <- lapply(seq_along(fitted$fits), function(i) {
      k <- fitted$settings$ks[[i]]
      reference <- fitted$fits[[i]]$cluster[som$DataWithClusters$SOM_Node]
      .ClusterSubsampleStability(data, reference, function(boot, model_seed) {
        refitted <- do.call(.CreateClusterModel_SOM_Hierarchical, c(list(
          data = boot, variables = variables, method = "finalize", final_k = k,
          linkage = linkage, distance = distance, seed_som = model_seed,
          stability_resamples = 0L), refit_args))
        dplyr::select(refitted$DataWithClusters, dplyr::all_of(c(".row_id", "Cluster")))
      }, stability_resamples, seed_stability + k, list(Classes = k),
      progress = stability_progress, stability_cores = stability_cores,
      memory_method = "som_hierarchical", som_nodes = length(occupancy),
      memory_variables = som$vars_used)
    })
    Stability <- .CombineClusterStabilities(stabilities, stability_resamples, seed_stability)
    Stability$settings$som_grid <- list(xdim = refit_args$som_xdim,
      ydim = refit_args$som_ydim, policy = "fixed_to_reference_fit")
    Stability$plots <- .ClusterStabilityPlots(Stability)
    rows <- dplyr::left_join(rows, Stability$summary, by = "Classes")
    # The map and assignments were assembled for the original candidate.
    # Keep that candidate fixed; stability supplies review evidence rather
    # than silently changing the fitted node labels after map assembly.
  }
  node_fit <- .HierarchicalAssignmentFit(som$ModelInfo_SOM$som_codes,
    best$medoids, distance, best$cluster)
  node_fit$NodeID <- seq_along(best$cluster)
  cluster_sizes <- dplyr::tibble(Cluster = best$cluster, ParticipantN = occupancy) %>%
    dplyr::group_by(.data$Cluster) %>%
    dplyr::summarise(NodeN = dplyr::n(), ParticipantN = sum(.data$ParticipantN), .groups = "drop")
  labels <- vapply(som$vars_used, function(v) .ClusterVariableLabel(data, v), character(1))
  ModelInfo <- list(hclust_model = fitted$tree, fit_table = rows, AHP = review$AHP,
    final_k = length(best$medoid_rows), linkage = linkage, distance = distance,
    node_cluster = best$cluster, medoids = best$medoids,
    medoid_nodes = best$medoid_rows, centers = best$centers,
    silhouette = best$silhouette, cluster_sizes = cluster_sizes,
    node_fit = node_fit, node_weighting = "uniform",
    FitDiagnostics = som$ModelInfo_SOM$SOMFit,
    plots = .HierarchicalPlots(fitted, selected, rows, labels, "Node prototype mean"))
  ModelInfo$plots$silhouette <- Cluster_PlotSilhouette(best$silhouette,
    title = NULL, observation_unit = "SOM node")
  ModelInfo$plots$profiles <- PlotGroupBoxplot(dplyr::mutate(som$DataWithClusters, dplyr::across(dplyr::all_of(ClusterVariableName), factor)),
    ClusterVariableName, som$vars_used)
  som$ModelInfo <- ModelInfo
  som$ModelInfo_Hierarchical <- ModelInfo
  som$ModelInfo_MClust <- NULL
  som$plots$fit_plot <- Cluster_PlotFitReview(rows)
  som$Stability <- Stability
  som$method <- method
  som$Specification$method <- "SOM + Hierarchical"
  som$Specification$candidate_grid <- dplyr::select(rows, "Classes")
  som$Specification$selected <- list(k = ModelInfo$final_k, linkage = linkage, distance = distance)
  som$Specification$stability <- if (is.null(Stability)) NULL else Stability$settings
  som$Specification$projection$assignment <- "hard"
  som$Specification$support$node_clustering <- "equal-weight SOM nodes; frozen node dendrogram labels"
  som$Specification$seeds$seed_stability <- seed_stability
  som$DataWithClusters <- .SOMHardClusterFitClass(som$DataWithClusters)
  som$DataWithClusters <- som$DataWithClusters
  som$ModelInfo$FitDiagnostics$table <- som$DataWithClusters
  som$ModelInfo_Hierarchical$FitDiagnostics$table <- som$DataWithClusters
  for (column in c("NodeDistanceToMedoid", "NodeAssignmentMargin", "NodeFlag_ProjectionDisagreement")) {
    source <- sub("^Node", "", column)
    som$DataWithClusters[[column]] <- node_fit[[source]][som$DataWithClusters$SOM_Node]
  }
  som$ModelFit$plots <- .ClusterConfidencePlots(som$DataWithClusters,
    "NodeAssignmentMargin", "SOM node margin to the closest other cluster medoid",
    prefix = "Training", bounded = FALSE)
  if (method == "exploratory") {
  }
  class(som) <- c("Pipeline_SOM_Hierarchical", class(som))
  som
}

# Hard node clustering provides no membership posterior. Classify map fit
# from novelty alone rather than treating absent probabilities as uncertainty.
.SOMHardClusterFitClass <- function(individual) {
  individual$FitClass <- .SOMFitClass(!is.na(individual$SOM_Node),
    if (is.null(individual[["Flag_Outlier"]])) individual[["DistanceFit"]] %in% "Outlier" else individual$Flag_Outlier,
    individual[["Flag_NewGroupMember"]], unusual = individual[["DistanceFit"]] %in% c("Unusual", "Outlier"))
  individual
}

# Copy a hard-label SOM projection's FitClass into every projected table and
# refresh the fit-class summaries that mention membership.
.SOMHardProjectionFitClass <- function(projected, individual) {
  for (column in names(individual)) projected$DataWithClusters[[column]] <- individual[[column]]
  projected$ProjectionFit$fit_class <- individual$FitClass
  projected$DataWithClusters$FitClass <- individual$FitClass
  projected$ProjectionFit$plots$projection_fit_class_bar <- .ClusterFitClassPlot(individual$FitClass)
  projected$ProjectionFit$by_cluster$PropUncertain <- NULL
  projected$ProjectionFit$policy$low_probability_threshold <- NULL
  projected
}

#' @noRd
#' @export
Cluster_Project.Pipeline_SOM_Hierarchical <- function (object, data, ClusterVariableName = object$ClusterVariableName, unusual_alpha = 0.01, outlier_alpha = 0.001, group_screen_alpha = 0.05, novel_group_min_n = 10L, novel_group_min_screens = 2L, novel_group_min_overlap = 0.5, benchmark_resamples = 500L, seed = 23492L, missing_variables = NULL, mask_recovery_threshold = 0.8, vars_cluster = NULL, min_observed = 0.5, ...) {
  .ProjectClusterNoExtraArgs(...)
  .ClusterRunProjection(match.call(expand.dots = FALSE), .ProjectCluster.Pipeline_SOM_Hierarchical, environment())
}

.ProjectCluster.Pipeline_SOM_Hierarchical <- function(object, data,
    ClusterVariableName = object$ClusterVariableName, ...) {
  projected <- Cluster_Project.Pipeline_SOM_MClust(object, data,
    ClusterVariableName = ClusterVariableName, ...)
  # Preserve all frozen-map fit flags, range checks, residuals, and summaries.
  # Missing mixture probabilities must not be interpreted as low certainty.
  projected$ProjectionFit$policy$assignment <- "frozen SOM best-matching node hierarchical label"
  projected$ProjectionFit$policy$membership_probability <- "unavailable; hierarchical labels have no posterior probabilities"
  projected$ProjectionFit$policy$low_probability_threshold <- NULL
  projected <- .SOMHardProjectionFitClass(projected,
    .SOMHardClusterFitClass(projected$DataWithClusters))
  projected$ModelInfo_MClust <- NULL
  node_fit <- object$ModelInfo_Hierarchical$node_fit
  node <- projected$DataWithClusters$SOM_Node
  for (column in c("DistanceToMedoid", "AssignmentMargin", "Flag_ProjectionDisagreement")) {
    name <- paste0("Node", column)
    projected$DataWithClusters[[name]] <- node_fit[[column]][node]
  }
  projected$ModelFit$plots <- .ClusterConfidencePlots(projected$DataWithClusters,
    "NodeAssignmentMargin", "SOM node margin to the closest other cluster medoid",
    prefix = "Projected", bounded = FALSE)
  projected$ModelInfo <- object$ModelInfo_Hierarchical
  projected$ModelInfo_Hierarchical <- object$ModelInfo_Hierarchical
  projection_specification <- projected$Specification$projection
  projected$Specification <- object$Specification
  projected$Specification$projection <- utils::modifyList(
    projected$Specification$projection, projection_specification)
  projected$Specification$projection$membership_probability <- "unavailable"
  class(projected) <- c("Project_SOM_Hierarchical", class(projected))
  projected
}
