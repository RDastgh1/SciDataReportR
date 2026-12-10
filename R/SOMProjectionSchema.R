#' Sanitize clustering values without changing the input table
#' @param data Input data frame.
#' @param variables Numeric columns actually used for clustering.
#' @return A copy with non-finite numeric values replaced by NA. A warning
#'   identifies columns containing infinities or NaN.
#' @noRd
.SOMFiniteData <- function(data, variables) {
  affected <- character()
  for (variable in intersect(variables, names(data))) {
    if (!is.numeric(data[[variable]])) next
    bad <- is.infinite(data[[variable]]) | is.nan(data[[variable]])
    if (any(bad)) {
      affected <- c(affected, variable)
      data[[variable]][bad] <- NA_real_
    }
  }
  if (length(affected)) warning("Non-finite clustering values treated as missing in: ",
    paste(affected, collapse = ", "), call. = FALSE)
  data
}

#' Restore all input rows and identifiers to a person-level table
#' @param table Table with unique internal .row_id values.
#' @param data Original input table with unique internal .row_id values.
#' @param id_var Optional original identifier column.
#' @return The table aligned to all input rows, retaining identifiers and NA
#'   values for rows absent from table. Statistical arrays are not altered.
#' @noRd
.SOMAlignPeople <- function(table, data, id_var = NULL) {
  if (anyDuplicated(table$.row_id) || anyDuplicated(data$.row_id)) {
    stop("Internal SOM row IDs must be unique.")
  }
  if (any(!table$.row_id %in% data$.row_id)) stop("Internal SOM table contains unmatched row IDs.")
  index <- match(data$.row_id, table$.row_id)
  table <- table[index, , drop = FALSE]
  table$.row_id <- data$.row_id
  if (!is.null(id_var) && id_var %in% names(data)) table[[id_var]] <- data[[id_var]]
  rownames(table) <- NULL
  table
}

#' Require the calibrated distance reference for projection
#' @param object Fitted SOM model.
#' @return Invisibly TRUE; otherwise a clear refit error.
#' @noRd
.SOMRequireCrossFit <- function(object) {
  distance <- object$DataWithClusters[["SOM_Distance_CrossFit"]]
  if (!length(distance) || !any(is.finite(distance))) {
    stop("Cross-fitted training distances are required for SOM projection; refit the model with cross-fitting enabled.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Return a full projection when no person can be mapped
#' @param object Fitted calibrated SOM model.
#' @param data Original projected rows with .row_id.
#' @param cluster_variable_name Output cluster column name.
#' @param settings Frozen soft assignment and boundary settings.
#' @param unusual_alpha,outlier_alpha,group_screen_alpha Unchanged person-level thresholds.
#' @param novel_group_min_n,novel_group_min_screens,novel_group_min_overlap Group controls.
#' @param benchmark_resamples,seed_benchmark,seed_novelty Projection controls.
#' @return A Project_SOMClust object with all input people, unavailable results
#'   marked NA, empty groups and residual rows aligned to the input.
#' @noRd
.SOMUnmappedProjection <- function(object, data, cluster_variable_name, settings,
    unusual_alpha, outlier_alpha, group_screen_alpha, novel_group_min_n, novel_group_min_screens,
    novel_group_min_overlap, benchmark_resamples, seed_benchmark, seed_novelty) {
  n <- nrow(data)
  df_Individual <- object$DataWithClusters[rep(NA_integer_, n), , drop = FALSE]
  df_Individual$.row_id <- data$.row_id
  df_Individual$SOM_Distance_Training <- df_Individual$SOM_Distance_CrossFit <- NULL
  for (column in c("NoveltyQ", "train_mean_dist", "train_sd_dist", "train_p90", "train_p95", "train_p99")) {
    df_Individual[[column]] <- rep(NA_real_, n)
  }
  for (column in c("Flag_OutsideTrainingRange", "Flag_NewGroupMember", "Flag_Outlier",
      "Flag_Unusual", "Flag_BeyondTraining")) df_Individual[[column]] <- rep(NA, n)
  df_Individual$FitClass <- .SOMFitClass(rep(FALSE, n), rep(NA, n),
    boundary = if (any(grepl("^SoftProb_", names(df_Individual)))) rep(NA, n) else NULL)
  policy <- .SOMDistancePolicy(sum(is.finite(object$DataWithClusters$SOM_Distance_CrossFit)), unusual_alpha, outlier_alpha, inform = FALSE)
  df_Individual <- .SOMPersonFit(df_Individual, policy, any(grepl("^SoftProb_", names(df_Individual))))
  df_Individual <- .SOMAlignPeople(df_Individual, data, object$id_var)
  df_Data <- data
  df_Data[[cluster_variable_name]] <- rep(NA_integer_, n)
  for (column in setdiff(names(df_Individual), c(".row_id", object$id_var, "Cluster"))) df_Data[[column]] <- df_Individual[[column]]
  training <- object$DataWithClusters
  training$Flag_Unusual <- training$NoveltyP <= group_screen_alpha
  training$SOM_Distance <- training$SOM_Distance_CrossFit
  distance <- training$SOM_Distance[is.finite(training$SOM_Distance)]
  df_Cohort <- .SOMCohortShift(distance, numeric(), numeric(), group_screen_alpha,
    training$SOM_Node, integer(), nrow(object$ModelFit$node), training$Cluster, integer())
  for (column in names(df_Cohort)[vapply(df_Cohort, is.numeric, logical(1))]) df_Cohort[[column]][] <- NA_real_
  df_Cohort$WithinNoShift <- rep(NA, 5)
  df_Cohort$Reference <- c(rep("crossfit", 3), "training SOM_Node", "training reported Cluster")
  groups <- .SOMScreenGroups(df_Individual, matrix(numeric(), 0, length(object$vars_used)),
    rep(FALSE, n), object, training, group_screen_alpha, 0, novel_group_min_n,
    novel_group_min_screens, novel_group_min_overlap)
  for (column in setdiff(names(groups$neighbourhood_tests), "NodeID")) groups$neighbourhood_tests[[column]][] <- NA
  for (column in setdiff(names(groups$screen_sensitivity), c("GroupScreenAlpha", "Members", "RecurringMembers"))) groups$screen_sensitivity[[column]][] <- NA
  groups$overall_excess[1, ] <- list(0L, NA_integer_, NA_real_, NA_real_, NA)
  groups$verdict <- "Group novelty not assessed: no mapped people."
  boundary <- .SOMBoundaryTables(df_Individual, settings$boundary_margin_threshold, settings$boundary_entropy_threshold)
  df_Residuals <- tibble::tibble(.row_id = data$.row_id)
  for (variable in object$vars_used) df_Residuals[[paste0("Resid_", variable)]] <- rep(NA_real_, n)
  df_Residuals <- .SOMAlignPeople(df_Residuals, data, object$id_var)
  metrics <- c("n_total", "n_complete", "n_missing", "training_mean_som_distance",
    "projected_mean_som_distance", "training_median_som_distance", "projected_median_som_distance",
    "mean_distance_ratio", "phenotype_drift_index", "outlier_n", "outlier_share", "unusual_share",
    "expected_unusual_share", "cluster_occupancy_js_divergence", "node_occupancy_js_divergence",
    "NewGroupMemberN", "NewGroupMemberShare",
    paste0("training_", names(.SOMBoundaryMetrics(training))),
    paste0("projected_", names(.SOMBoundaryMetrics(df_Individual))),
    "one_person_node_share", "rough_expected_rate_unfamiliar_profiles")
  summary <- tibble::tibble(metric = metrics, value = NA_real_)
  summary$value[1:3] <- c(n, 0, n)
  summary$value[4] <- mean(distance)
  summary$value[6] <- stats::median(distance)
  for (metric in names(.SOMBoundaryMetrics(training))) {
    summary$value[summary$metric == paste0("training_", metric)] <- .SOMBoundaryMetrics(training)[[metric]]
  }
  df_ByCluster <- tibble::tibble(Cluster = integer(), n = integer())
  for (column in c("mean_distance", "median_distance", "mean_probability", "median_probability",
      "mean_distance_percentile", "median_distance_percentile", "median_novelty_p", "prop_outlier",
      "prop_unusual", "prop_new_group", "prop_uncertain", names(.SOMBoundaryMetrics(df_Individual)))) {
    df_ByCluster[[column]] <- numeric()
  }
  df_Drift <- tibble::tibble(Variable = object$vars_used, Label = unname(object$Specification$variable_labels[object$vars_used]))
  for (column in c("proj_mean_residual", "proj_mean_sq_residual", "proj_median_sq_residual", "proj_share_of_distance",
      "train_mean_residual", "train_mean_sq_residual", "train_median_sq_residual", "mean_sq_residual_ratio",
      "median_sq_residual_ratio")) df_Drift[[column]] <- NA_real_
  result <- list(NoveltyGroups = groups, vars_used = object$vars_used,
    ClusterVariableName = cluster_variable_name, DataWithClusters = df_Data,
    ModelFit = list(node = object$ModelFit$node, plots = list(individual_ProbAssignedDensity = NULL)),
    ProjectionFit = list(individual = df_Individual, summary = summary,
      by_cluster = df_ByCluster,
      boundary_summary = boundary$boundary_summary, boundary_threshold_grid = boundary$boundary_threshold_grid,
      cohort_shift = df_Cohort, cohort_verdict = "Cohort shift not assessed: no mapped people.",
      variable_drift = df_Drift,
      residuals = df_Residuals, out_of_support = tibble::tibble(Variable = character()),
      policy = list(novelty = "Cross-fitted reference; not assessed without mapped people.",
        residual_reference = "cross-fitted residuals",
        no_shift_benchmark = "Unavailable without mapped people; cluster prevalence has no valid P value and its descriptive range excludes map and mixture training uncertainty and is too narrow.",
        unusual_alpha = unusual_alpha, outlier_alpha = outlier_alpha, group_screen_alpha = group_screen_alpha,
        uncertainty = "Saved soft boundary thresholds", boundary_margin_threshold = settings$boundary_margin_threshold,
        boundary_entropy_threshold = settings$boundary_entropy_threshold,
        distance_metric = "Euclidean distance (Z-score units) to frozen SOM best-matching unit",
        range_policy = "Values beyond observed training minima or maxima are warned but mapped when complete"),
      plots = stats::setNames(rep(list(NULL), 12), c("distance_hist", "training_vs_projected_distance_density",
        "training_vs_projected_distance_qq", "projection_fit_class_bar", "novelty_p_hist", "variable_drift",
        "unusual_by_cluster", "som_grid_map", "Boxplot", "Circular", "Line", "Cloud"))),
    ModelInfo_SOM = object$ModelInfo_SOM, ModelInfo_MClust = object$ModelInfo_MClust,
    Specification = list(projection = list(distance_fit = policy, unusual_alpha = unusual_alpha, outlier_alpha = outlier_alpha, group_screen_alpha = group_screen_alpha,
      benchmark_resamples = benchmark_resamples, seed_benchmark = seed_benchmark, seed_novelty = seed_novelty,
      novel_group_min_n = novel_group_min_n, novel_group_min_screens = novel_group_min_screens,
      novel_group_min_overlap = novel_group_min_overlap)))
  result$Specification$projection <- utils::modifyList(result$Specification$projection,
    .SOMProjectionReviewSettings(object, training, 0L, benchmark_resamples,
      seed_benchmark, group_screen_alpha, novel_group_min_n, novel_group_min_screens,
      novel_group_min_overlap))
  class(result) <- c("Project_SOMClust", "list")
  message("No projected people can be mapped: clustering variables are incomplete; returning unavailable diagnostics.")
  result
}
