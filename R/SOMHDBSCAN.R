#' Fit HDBSCAN clusters on a frozen self-organizing map
#'
#' @description Fit a self-organizing map (SOM), then group its nodes using HDBSCAN on the node
#'   profiles.
#'
#' @section Data requirements:
#' Name ordered factors explicitly in `variables` to include them. The model uses
#' their level ranks and applies the same ranks to new participants.
#'
#' Use one row per participant and numeric columns on comparable scales. Check the
#'   number of complete rows available to train the map.
#'
#' @section Choosing the number of clusters:
#' HDBSCAN determines the number of clusters. Use `method = "exploratory"` to compare
#'   `minPts_range` and `cluster_selection_epsilon_range`. With `method = "finalize"`,
#'   specify `final_minPts` and `final_cluster_selection_epsilon`.
#'
#' @section Evaluating cluster quality:
#' Check how many nodes and participants are classified as noise. Compare the size
#'   and stability of the remaining groups. Use `stability_resamples` to assess how
#'   often the groups recur in subsamples.
#'
#' @section Assigning new participants:
#' Pass the fitted model and the new data to [Cluster_Project()]. Find each
#'   participant’s best-matching node on the training map and use its saved cluster or
#'   noise label.
#'
#' @section Limitations:
#' Density is measured across nodes. A densely populated node can still be classified
#'   as noise.
#'
#' @param data Data frame used to train the SOM and node-level HDBSCAN model.
#' @param variables Numeric variables used for SOM training.
#' @param method Either `"exploratory"` or `"finalize"`.
#' @param minPts_range Candidate HDBSCAN minimum-point settings for SOM nodes.
#' @param cluster_selection_epsilon_range Candidate HDBSCAN extraction epsilon settings.
#' @param final_minPts Optional finalized HDBSCAN minimum-point setting.
#' @param final_cluster_selection_epsilon Optional finalized extraction epsilon.
#' @param ClusterVariableName Name of the appended cluster column.
#' @param stability_resamples Number of 90% participant subsample refits used
#'   for the selected model's stability in either mode. Subsamples are drawn
#'   without replacement and
#'   reuse the reference model's resolved SOM grid dimensions.
#' @param stability_progress Whether to print subsample progress messages.
#' @param stability_cores Number of workers for stability refits. `NULL` uses
#'   a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of
#'   available RAM. Explicit values warn when their estimated memory exceeds
#'   this budget.
#' @param ... SOM map and preprocessing controls passed to
#'   [CreateClusterModel_SOM_MClust()]. Unknown names error. Assignment is
#'   always hard and node weighting uniform; neither can be overridden.
#' @inheritSection cluster-stability-output Stability output
#' @return A `Pipeline_SOM_HDBSCAN` object containing frozen SOM and HDBSCAN
#'   node models, assignments, diagnostics, and a projection specification.
#'   Persistence and minimum node-cluster size are higher-is-better, noise
#'   proportion is lower-is-better, and extracted class count is data-derived.
#'   Mapped people inherit integer node labels, including noise as Cluster 0;
#'   only incomplete people have NA clusters. fit_table$Classes and
#'   fit_table$NoiseProportion describe nodes. ParticipantClasses and
#'   ParticipantNoiseProportion describe the mapped training people under each
#'   candidate. These additional diagnostics do not change candidate ranking.
#'   Specification$selected records minPts and lowercase epsilon, matching
#'   [CreateClusterModel_HDBSCAN()].
#' @param seed Root seed, default 23492L. Derived seeds preserve the previous
#'   SOM (934521), node-clustering (93421) and cross-fit (934523) streams.
#'   The derived stability seed defaults to 93422; all seeds are stored in Specification.
#' @inheritParams CreateClusterModel_SOM_MClust
#'
#' @references
#' The model uses `kohonen::supersom()` for the map and `dbscan::hdbscan()`
#' for clustering.
#'
#' Wehrens R, Kruisselbrink J (2018). Flexible Self-Organizing Maps in
#' kohonen 3.0. Journal of Statistical Software, 87(7), 1-18.
#' \doi{10.18637/jss.v087.i07}
#'
#' Hahsler M, Piekenbrock M, Doran D (2019). dbscan: Fast Density-Based
#' Clustering with R. Journal of Statistical Software, 91(1), 1-30.
#' \doi{10.18637/jss.v091.i01}
#'
#' @export
#' @seealso [Cluster_Project()],
#'   [Cluster_CompareModels()],
#'   [Cluster_CompareMethodStability()]
CreateClusterModel_SOM_HDBSCAN <- function (data, variables = NULL, method = c("exploratory", "finalize"), minPts_range = 2:10, cluster_selection_epsilon_range = c(0,
    0.05, 0.1), final_minPts = NULL, final_cluster_selection_epsilon = NULL, ClusterVariableName = "Cluster",
    seed = 23492L, som_xdim = NULL, som_ydim = NULL, map_from = NULL, grid_screen_args = list(),
    stability_resamples = 0L, stability_progress = FALSE, stability_cores = NULL, ...)
.ClusterRunModel(match.call(expand.dots = FALSE), .CreateClusterModel_SOM_HDBSCAN, environment())

.CreateClusterModel_SOM_HDBSCAN <- function(data, variables = NULL,
    method = c("exploratory", "finalize"),
    minPts_range = 2:10,
    cluster_selection_epsilon_range = c(0, 0.05, 0.10),
    final_minPts = NULL, final_cluster_selection_epsilon = NULL,
    ClusterVariableName = "Cluster", seed_som = 23492L, seed_hdbscan = 23492L,
    stability_resamples = 0L, seed_stability = seed_hdbscan + 1L,
    stability_progress = FALSE, stability_cores = NULL,
    ...) {
  supplied <- list(minPts_range = !missing(minPts_range),
    cluster_selection_epsilon_range = !missing(cluster_selection_epsilon_range),
    final_minPts = !missing(final_minPts),
    final_cluster_selection_epsilon = !missing(final_cluster_selection_epsilon))
  if (!requireNamespace("dbscan", quietly = TRUE)) {
    stop("Package 'dbscan' is required.")
  }
  stability_resamples <- .ValidateClusterStability(
    stability_resamples, seed_stability, stability_progress, stability_cores)
  method <- .ClusterMethod(method)
  .ValidateClusterLifecycle(method,
    supplied[c("minPts_range", "cluster_selection_epsilon_range")],
    supplied[c("final_minPts", "final_cluster_selection_epsilon")])
  if (method == "finalize" &&
      (is.null(final_minPts) || is.null(final_cluster_selection_epsilon))) {
    stop("final_minPts and final_cluster_selection_epsilon are required for method = 'finalize'.")
  }
  grid <- if (method == "finalize") {
    expand.grid(MinPts = final_minPts,
      Epsilon = if (is.null(final_cluster_selection_epsilon)) 0 else final_cluster_selection_epsilon)
  } else expand.grid(MinPts = minPts_range,
    Epsilon = cluster_selection_epsilon_range)

  # This pipeline clusters the SOM node prototypes with HDBSCAN, so the SOM's own
  # latent-profile grid is not just unused, it is the most expensive step in
  # the run. Handing the node clustering to .CreateClusterModel_SOM_MClust()
  # keeps its frozen scaling, SOM fit, node-to-individual mapping, and
  # projection contract while skipping the profile fits entirely.
  ModelInfo_HDBSCAN <- NULL
  node_clusters <- NULL
  som_args <- list(...)
  if (any(c("assignment", "node_weighting", ".NodeClusterFn", ".CandidatePairs") %in% names(som_args))) {
    stop("SOM + HDBSCAN uses hard best-matching-node assignment and uniform node weighting.")
  }
  ClusterSOMNodes <- function(codes) {
    fits <- lapply(seq_len(nrow(grid)), function(i) {
      dbscan::hdbscan(codes, minPts = grid$MinPts[[i]],
        cluster_selection_epsilon = grid$Epsilon[[i]])
    })
    node_clusters <<- lapply(fits, function(fit) fit$cluster)
    fit_table <- dplyr::bind_rows(lapply(seq_along(fits), function(i) {
      fit <- fits[[i]]
      sizes <- table(fit$cluster[fit$cluster > 0])
      dplyr::tibble(MinPts = grid$MinPts[[i]], Epsilon = grid$Epsilon[[i]],
        Classes = length(sizes), Persistence = mean(fit$cluster_scores, na.rm = TRUE),
        NoiseProportion = mean(fit$cluster == 0),
        MinClusterN = if (length(sizes)) min(sizes) else 0L)
    }))
    review <- .ClusterAHP(fit_table,
      higher = c("Persistence", "MinClusterN"), lower = "NoiseProportion",
      setting = "SOM-node HDBSCAN setting")
    best_i <- if (method == "finalize") 1L else {
      recommended <- which(review$fit_table$Recommended)
      if (length(recommended)) recommended[[1]] else 1L
    }
    node_fit <- fits[[best_i]]
    node_fit$cluster <- as.integer(node_fit$cluster)
    ModelInfo_HDBSCAN <<- list(
      hdbscan_model = node_fit, node_cluster = node_fit$cluster,
      fit_table = review$fit_table, AHP = review$AHP,
      final_minPts = grid$MinPts[[best_i]],
      final_cluster_selection_epsilon = grid$Epsilon[[best_i]],
      model_status = method)
    list(
      node_cluster = node_fit$cluster,
      fit_table = review$fit_table,
      ahp_best_row = review$AHP$ahp_best_row,
      recommendation = review$AHP$recommendation,
      best_fit_name = paste0(
        "hdbscan_minPts_", grid$MinPts[[best_i]],
        "_epsilon_", grid$Epsilon[[best_i]]),
      fit_plot = Cluster_PlotFitReview(review$fit_table, x = "MinPts"))
  }

  # Reuse the established, tested SOM fitting and frozen scaling workflow.
  som <- .CreateClusterModel_SOM_MClust(
    data = data, variables = variables, method = "exploratory", ...,
    ClusterVariableName = ClusterVariableName, seed_som = seed_som,
    seed_mixture = seed_hdbscan, stability_resamples = 0L,
    assignment = "hard", node_weighting = "uniform",
    .NodeClusterFn = ClusterSOMNodes)
  occupancy <- tabulate(som$DataWithClusters$SOM_Node, nrow(som$ModelInfo_SOM$som_codes))
  ModelInfo_HDBSCAN$fit_table$ParticipantClasses <- vapply(node_clusters,
    function(cluster) length(unique(cluster[occupancy > 0 & cluster > 0])), integer(1))
  ModelInfo_HDBSCAN$fit_table$ParticipantNoiseProportion <- vapply(node_clusters,
    function(cluster) sum(occupancy[cluster == 0]) / sum(occupancy), numeric(1))
  som$ModelInfo_MClust$fit_table <- ModelInfo_HDBSCAN$fit_table
  som$ModelInfo_HDBSCAN <- ModelInfo_HDBSCAN
  som$ModelInfo <- ModelInfo_HDBSCAN
  selected_minPts <- ModelInfo_HDBSCAN$final_minPts
  selected_epsilon <- ModelInfo_HDBSCAN$final_cluster_selection_epsilon
  projection_settings <- som$Specification$projection
  som$Specification <- .ClusterSpecification("SOM + HDBSCAN", som$vars_used,
    list(seed_som = seed_som, seed_hdbscan = seed_hdbscan),
    list(ZScoreObject = som$ZScoreObject, SOM = som$Specification$preprocessing$SOM),
    grid, list(minPts = selected_minPts, epsilon = selected_epsilon),
    !is.na(som$DataWithClusters$SOM_Distance),
    list(projection = "frozen SOM node to HDBSCAN label"))
  som$method <- method
  som$Specification$projection <- projection_settings
  class(som) <- unique(c("Pipeline_SOM_HDBSCAN", class(som)))
  # The node labels reached the individuals through the shared SOM assembly,
  # so ModelFit$individual and DataWithClusters already carry them.
  individual <- som$DataWithClusters
  if (stability_resamples > 0L) {
    stability_args <- list(...)
    stability_args$.compute_crossfit <- FALSE
    stability_args$map_from <- NULL
    stability_args$som_xdim <- som$Specification$preprocessing$SOM$som_xdim_used
    stability_args$som_ydim <- som$Specification$preprocessing$SOM$som_ydim_used
    reference <- individual$Cluster
    Stability <- .ClusterSubsampleStability(data, reference, function(boot, model_seed) {
      fitted <- do.call(.CreateClusterModel_SOM_HDBSCAN, c(list(
        data = boot, variables = variables, method = "finalize",
        final_minPts = selected_minPts,
        final_cluster_selection_epsilon = selected_epsilon,
        ClusterVariableName = ".scidr_stability_cluster",
        seed_som = model_seed, seed_hdbscan = model_seed,
        stability_resamples = 0L), stability_args))
      dplyr::select(
        fitted$DataWithClusters, dplyr::all_of(c(".row_id", "Cluster")))
    }, resamples = stability_resamples, seed = seed_stability,
    candidate = list(MinPts = selected_minPts, Epsilon = selected_epsilon),
    noise_label = 0L, progress = stability_progress,
    stability_cores = stability_cores, memory_method = "som_hdbscan",
    som_nodes = nrow(som$ModelInfo_SOM$som_codes), memory_variables = variables)
    Stability$settings$som_grid <- list(
      xdim = stability_args$som_xdim,
      ydim = stability_args$som_ydim,
      policy = "fixed_to_reference_fit")
    Stability$plots <- .ClusterStabilityPlots(Stability)
    som$Stability <- Stability
    som$Specification$stability <- Stability$settings
    som$ModelInfo_HDBSCAN$fit_table <- dplyr::left_join(
      som$ModelInfo_HDBSCAN$fit_table, Stability$summary,
      by = c("MinPts", "Epsilon"))
    som$ModelInfo <- som$ModelInfo_HDBSCAN
  } else {
    som$Stability <- NULL
  }
  som
}

#' Project cases onto a SOM + HDBSCAN model
#'
#' @description Maps cases to the frozen SOM, then assigns the HDBSCAN label
#' of each best-matching node. This is not a refitted or native HDBSCAN
#' prediction; its distance diagnostic is distance to the frozen SOM BMU.
#' @param object A `CreateClusterModel_SOM_HDBSCAN()` result.
#' @param data New cases to map to the frozen SOM nodes.
#' @param ClusterVariableName Name of the projected cluster column.
#' @param ... Additional arguments passed to [Cluster_Project()].
#' @return A `Project_SOMHDBSCAN` result. Assignment is inherited from the
#'   projected case's frozen best-matching SOM node; it is not a native
#'   HDBSCAN prediction.
#' @noRd
#' @export


#' @noRd
#' @export
Cluster_Project.Pipeline_SOM_HDBSCAN <- function (object, data, ClusterVariableName = object$ClusterVariableName, unusual_alpha = 0.01, outlier_alpha = 0.001, group_screen_alpha = 0.05, novel_group_min_n = 10L, novel_group_min_screens = 2L, novel_group_min_overlap = 0.5, benchmark_resamples = 500L, seed = 23492L, missing_variables = NULL, mask_recovery_threshold = 0.8, vars_cluster = NULL, min_observed = 0.5, ...) {
  .ProjectClusterNoExtraArgs(...)
  .ClusterRunProjection(match.call(expand.dots = FALSE), .ProjectCluster.Pipeline_SOM_HDBSCAN, environment())
}

.ProjectCluster.Pipeline_SOM_HDBSCAN <- function(object, data,
    ClusterVariableName = object$ClusterVariableName, ...) {

  # The canonical SOM + Mclust projector accepts the inherited class.
  projected <- Cluster_Project.Pipeline_SOM_MClust(
    object, data, ClusterVariableName = ClusterVariableName, ...
  )
  node_cluster <- object$ModelInfo_HDBSCAN$node_cluster
  projected$DataWithClusters$Cluster <- node_cluster[
    projected$DataWithClusters$SOM_Node]
  projected$DataWithClusters$Cluster <- projected$DataWithClusters$Cluster
  projected$DataWithClusters[[ClusterVariableName]] <- projected$DataWithClusters$Cluster
  # Cluster 0 is HDBSCAN noise: nodes the density clustering left unlabelled.
  # It is reported as a cluster, not as novelty; novelty comes from distances.
  projected <- .SOMHardProjectionFitClass(projected,
    .SOMHardClusterFitClass(projected$DataWithClusters))
  projected$ProjectionFit$by_cluster <- projected$DataWithClusters %>%
    dplyr::filter(!is.na(.data$Cluster)) %>%
    dplyr::group_by(.data$Cluster) %>%
    dplyr::summarise(
      n = dplyr::n(),
      mean_distance = mean(.data$SOM_Distance, na.rm = TRUE),
      median_distance = stats::median(.data$SOM_Distance, na.rm = TRUE),
      median_novelty_p = stats::median(.data$NoveltyP, na.rm = TRUE),
      prop_outlier = mean(.data$Flag_Outlier, na.rm = TRUE),
      prop_unusual = mean(.data$Flag_Unusual, na.rm = TRUE),
      prop_new_group = mean(.data$Flag_NewGroupMember, na.rm = TRUE),
      .groups = "drop")
  projected$ProjectionFit$by_cluster <- dplyr::left_join(projected$ProjectionFit$by_cluster,
    .SOMBoundaryByCluster(projected$DataWithClusters), by = "Cluster")
  probability_plot_data <- projected$DataWithClusters %>%
    dplyr::filter(!is.na(.data$Cluster), is.finite(.data$MembershipProbability)) %>%
    dplyr::mutate(Cluster = factor(.data$Cluster))
  projected$ModelFit$plots$individual_ProbAssignedDensity <-
    .SOMAssignedProbabilityPlot(probability_plot_data)
  projected$ProjectionFit$plots$unusual_by_cluster <- ggplot2::ggplot(
    projected$ProjectionFit$by_cluster,
    ggplot2::aes(x = factor(.data$Cluster), y = .data$prop_unusual)
  ) +
    ggplot2::geom_col() +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Unusual projected profiles by HDBSCAN cluster",

      x = "HDBSCAN cluster", y = "Proportion"
    )
  projected$ProjectionFit$policy$assignment <-
    "frozen SOM best-matching node HDBSCAN label"
  projected$ModelInfo_HDBSCAN <- object$ModelInfo_HDBSCAN
  projection_settings <- projected$Specification
  projected$Specification <- object$Specification
  projected$Specification$projection <- projection_settings$projection
  projected$Specification$seed <- projection_settings$seed
  projected$Specification$seeds <- projection_settings$seeds
  class(projected) <- c("Project_SOMHDBSCAN", class(projected))
  projected
}
