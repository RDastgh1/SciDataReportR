
# Node-level columns that describe an individual's assignment: the node's
# cluster and its posterior summaries, without the node's prototype vector.
.SOMNodeAssignments <- function(node_df) {
  dplyr::select(node_df, dplyr::any_of(c("NodeID", "Cluster", "max_prob",
    "prob_assigned", "uncertainty")), dplyr::matches("^prob_[0-9]+$"))
}

#' Probability of the reported SOM cluster
#' @param individual Row-aligned assignment table with reported `Cluster`.
#' @param assignment Frozen assignment policy, `soft` or `hard`.
#' @return The table with `node_prob_assigned` retaining the node's posterior
#'   for its own cluster, and `prob_assigned` describing the reported cluster
#'   using its `SoftProb_*` under soft assignment. Hard assignments retain the
#'   node posterior; workflows without probabilities retain NA.
#' @noRd
.SOMReportedProbability <- function(individual, assignment) {
  individual$node_prob_assigned <- individual$prob_assigned
  if (assignment == "soft") {
    columns <- grep("^SoftProb_", names(individual), value = TRUE)
    if (length(columns)) {
      index <- match(paste0("SoftProb_", individual$Cluster), columns)
      probability <- as.matrix(individual[, columns, drop = FALSE])
      individual$prob_assigned <- probability[cbind(seq_len(nrow(individual)), index)]
    } else individual$prob_assigned <- NA_real_
  }
  individual
}

.SOMSoftProjection <- function(zmat, som_codes, node_df, n_nodes = 3L,
    margin_threshold = 0.20, entropy_threshold = 0.60,
    soft_kernel = c("inverse", "gaussian"), soft_bandwidth = NULL) {
  soft_kernel <- match.arg(soft_kernel)
  prob_cols <- grep("^prob_[0-9]+$", names(node_df), value = TRUE)
  if (!length(prob_cols)) return(NULL)
  distance2 <- outer(rowSums(zmat^2), rowSums(som_codes^2), "+") - 2 * tcrossprod(zmat, som_codes)
  distance2 <- pmax(distance2, 0)
  n_nodes <- min(as.integer(n_nodes), ncol(distance2))
  nearest <- t(apply(distance2, 1, order)[seq_len(n_nodes), , drop = FALSE])
  if (n_nodes == 1L) nearest <- matrix(nearest, ncol = 1L)
  d2 <- matrix(distance2[cbind(rep(seq_len(nrow(distance2)), n_nodes), as.vector(nearest))], ncol = n_nodes)
  zero_distance <- d2 <= sqrt(.Machine$double.eps)
  weights <- 1 / pmax(d2, 1e-12)
  if (soft_kernel == "gaussian") {
    if (is.null(soft_bandwidth)) soft_bandwidth <- stats::median(sqrt(d2[, 1]))
    if (!is.finite(soft_bandwidth) || soft_bandwidth <= 0) soft_bandwidth <- 1
    # Subtract each row's minimum before exponentiation to avoid underflow.
    weights <- exp(-(d2 - apply(d2, 1, min)) / (2 * soft_bandwidth^2))
  }
  if (soft_kernel == "inverse" && any(zero_distance)) {
    rows_with_zero <- which(rowSums(zero_distance) > 0L)
    weights[rows_with_zero, ] <- zero_distance[rows_with_zero, , drop = FALSE]
  }
  weights <- weights / rowSums(weights)
  node_prob <- as.matrix(node_df[, prob_cols, drop = FALSE])
  probability <- matrix(0, nrow(zmat), ncol(node_prob))
  for (j in seq_len(n_nodes)) probability <- probability + weights[, j] * node_prob[nearest[, j], , drop = FALSE]
  probability <- probability / rowSums(probability)
  ordered <- t(apply(probability, 1, sort, decreasing = TRUE))
  entropy <- -rowSums(probability * log(pmax(probability, .Machine$double.eps))) / log(ncol(probability))
  margin <- ordered[, 1] - ordered[, 2]
  reason <- ifelse(margin < margin_threshold & entropy > entropy_threshold, "both",
    ifelse(margin < margin_threshold, "low_margin", ifelse(entropy > entropy_threshold, "high_entropy", NA_character_)))
  # The nearest nodes, their distances and weights are returned so that
  # ExplainSOMAssignment() shows exactly the numbers used here.
  list(cluster = max.col(probability, ties.method = "first"), probability = probability, entropy = entropy,
    margin = margin, boundary = !is.na(reason), reason = reason, bandwidth = soft_bandwidth,
    nearest = nearest, distance = sqrt(d2), weights = weights)
}

# Convert candidate-specific node posterior output into the lightweight node
# table used by hard and soft participant projection.  Keeping this separate
# lets stability score every shortlisted Mclust candidate with its own node
# posterior probabilities rather than borrowing the exploratory winner.
.SOMNodePosteriorTable <- function(node_posterior) {
  probability <- as.matrix(node_posterior$prob)
  colnames(probability) <- paste0("prob_", seq_len(ncol(probability)))
  node_df <- dplyr::bind_cols(
    dplyr::tibble(NodeID = seq_len(nrow(probability)),
      Cluster = as.integer(node_posterior$cluster)),
    dplyr::as_tibble(probability)
  )
  probability_columns <- grep("^prob_[0-9]+$", names(node_df), value = TRUE)
  node_df %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      max_prob = max(dplyr::c_across(dplyr::all_of(probability_columns)), na.rm = TRUE),
      prob_assigned = dplyr::c_across(dplyr::all_of(probability_columns))[Cluster],
      uncertainty = 1 - max_prob
    ) %>%
    dplyr::ungroup()
}

# Per-variable residuals from each participant's best-matching unit. The
# squared residuals sum to the squared SOM distance, so each variable's share
# says how much of a participant's misfit it explains.
.SOMResiduals <- function(zmat, som_codes, bmu, variables, row_ids) {
  if (ncol(zmat) != length(variables)) {
    stop("Internal error: SOM residual columns do not match the clustering variables.")
  }
  residual <- zmat - som_codes[bmu, , drop = FALSE]
  colnames(residual) <- variables
  squared <- residual^2
  total <- rowSums(squared)
  top_index <- max.col(squared, ties.method = "first")
  residuals <- dplyr::bind_cols(
    dplyr::tibble(.row_id = row_ids),
    dplyr::as_tibble(residual, .name_repair = "minimal") %>%
      stats::setNames(paste0("Resid_", variables)))
  top <- dplyr::tibble(
    .row_id = row_ids,
    Top_Distance_Variable = variables[top_index],
    Top_Distance_Share = ifelse(total > 0,
      squared[cbind(seq_along(top_index), top_index)] / total, NA_real_))
  list(residuals = residuals, top = top, residual = residual)
}

# Cohort-level summary of which variables the map represents least well.
.SOMVariableContribution <- function(som_residuals, variables, data) {
  residual <- som_residuals$residual
  mean_sq <- colMeans(residual^2)
  labels <- vapply(variables, function(v) {
    label <- if (v %in% names(data)) attr(data[[v]], "label", exact = TRUE) else NULL
    if (is.null(label) || !nzchar(label)) v else as.character(label)[1]
  }, character(1))
  dplyr::tibble(
    Variable = variables,
    Label = unname(labels),
    mean_residual = unname(colMeans(residual)),
    mean_sq_residual = unname(mean_sq),
    median_sq_residual = unname(apply(residual^2, 2, stats::median)),
    share_of_distance = unname(mean_sq / sum(mean_sq))
  )
}

# Criterion weights for the composite rank index. NULL gives equal weights; a
# named vector gives explicit weights; a reciprocal pairwise-comparison matrix
# gives Analytic Hierarchy Process weights (principal eigenvector) and Saaty's
# consistency ratio.
.ResolveCompositeWeights <- function(criteria_weights) {
  criteria <- c("AIC", "BIC", "Entropy", "Reproducibility", "Posterior", "Boundary")
  if (is.null(criteria_weights)) {
    return(list(weights = NULL, method = "equal", pairwise = NULL,
      consistency_ratio = NULL))
  }
  if (is.matrix(criteria_weights)) {
    pairwise <- criteria_weights
    n <- nrow(pairwise)
    if (n != ncol(pairwise) || n < 2 || is.null(rownames(pairwise)) ||
        !identical(rownames(pairwise), colnames(pairwise))) {
      stop("A criteria_weights matrix must be square with matching row and column names.")
    }
    if (length(setdiff(rownames(pairwise), criteria))) {
      stop("criteria_weights may only compare: ", paste(criteria, collapse = ", "), ".")
    }
    if (any(!is.finite(pairwise)) || any(pairwise <= 0) ||
        any(abs(pairwise * t(pairwise) - 1) > 1e-6)) {
      stop("A criteria_weights matrix must be positive and reciprocal (a[j, i] = 1 / a[i, j]).")
    }
    eigen_result <- eigen(pairwise)
    lead <- which.max(Re(eigen_result$values))
    weights <- abs(Re(eigen_result$vectors[, lead]))
    weights <- stats::setNames(weights / sum(weights), rownames(pairwise))
    lambda_max <- Re(eigen_result$values[lead])
    random_index <- c(0, 0, 0.58, 0.90, 1.12, 1.24)[n]
    consistency_ratio <- if (random_index > 0) {
      ((lambda_max - n) / (n - 1)) / random_index
    } else {
      0
    }
    if (consistency_ratio > 0.10) {
      warning("The criteria_weights pairwise comparisons are inconsistent (consistency ratio = ",
        sprintf("%.2f", consistency_ratio), " > 0.10); consider revising them.")
    }
    return(list(weights = weights, method = "AHP pairwise", pairwise = pairwise,
      consistency_ratio = consistency_ratio))
  }
  if (!is.numeric(criteria_weights) || is.null(names(criteria_weights)) ||
      length(setdiff(names(criteria_weights), criteria)) ||
      anyDuplicated(names(criteria_weights)) ||
      any(!is.finite(criteria_weights)) || any(criteria_weights < 0) ||
      sum(criteria_weights) <= 0) {
    stop("criteria_weights must be NULL, a named non-negative numeric vector over ",
      paste(criteria, collapse = ", "), ", or a pairwise-comparison matrix.")
  }
  list(weights = criteria_weights / sum(criteria_weights), method = "user-specified",
    pairwise = NULL, consistency_ratio = NULL)
}

.NodeOccupancyJSD <- function(training_counts, projected_counts) {
  if (length(training_counts) != length(projected_counts)) {
    stop("training_counts and projected_counts must have the same length.")
  }
  if (!length(training_counts) || sum(training_counts) <= 0 || sum(projected_counts) <= 0) {
    return(NA_real_)
  }
  p <- training_counts / sum(training_counts)
  q <- projected_counts / sum(projected_counts)
  midpoint <- 0.5 * (p + q)
  0.5 * sum(ifelse(p > 0, p * log2(p / midpoint), 0)) +
    0.5 * sum(ifelse(q > 0, q * log2(q / midpoint), 0))
}

.SOMAssignedProbabilityPlot <- function(probability_data) {
  has_probability_spread <- nrow(probability_data) > 1L &&
    diff(range(probability_data$prob_assigned)) > 1e-06
  if (has_probability_spread) {
    return(
      ggplot2::ggplot(probability_data, ggplot2::aes(x = .data$prob_assigned)) +
        ggplot2::geom_density(fill = "darkblue", alpha = 0.7) +
        ggplot2::facet_wrap(~Cluster, scales = "free_y", nrow = 1) +
        ggplot2::coord_cartesian(xlim = c(0, 1)) +
        ggplot2::theme_bw() +
        ggplot2::labs(
          title = "Assigned posterior probability by cluster",
          x = "Posterior probability for assigned cluster", y = "Density"
        )
    )
  }
  ggplot2::ggplot(probability_data,
    ggplot2::aes(x = .data$prob_assigned, y = .data$Cluster)) +
    ggplot2::geom_rug(sides = "b", alpha = 0.65) +
    ggplot2::geom_point(alpha = 0.55,
      position = ggplot2::position_jitter(height = 0.08)) +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Assigned posterior probability by cluster",
      subtitle = "Near-constant probabilities: a density cannot be estimated meaningfully",
      x = "Posterior probability for assigned cluster", y = "Cluster"
    )
}

#' Project new data onto an existing SOM clinical phenotype space
#'
#' @description
#' Train once, project many: a reusable unsupervised clinical phenotyping
#' framework that learns phenotype structure in a training cohort and projects
#' new participants into the fixed phenotype space while quantifying membership
#' uncertainty and projection fit. Given a fitted
#' \code{CreateClusterModel_SOM_MClust()}
#' object, project a new data frame onto:
#' \itemize{
#'   \item The same Z-score scaling (via SciDataReportR::ProjectZScore()) when
#'         the training object used computed or projected Z-scores.
#'   \item The same SOM (kohonen), using \code{kohonen::map()}.
#'   \item The same node-level latent profiles and posterior probabilities.
#' }
#'
#' If the training object used \code{ZScoreType = "PreZScored"}, this function
#' expects the new data already contains the same Z-score columns (by name)
#' stored in \code{object$ZScoreVars}. No re-zscoring is performed.
#'
#' For each projected case, the function:
#' \itemize{
#'   \item Assigns a SOM node and distance to BMU.
#'   \item Maps node-level cluster/posterior probabilities to the individual.
#'   \item Scores novelty at three levels (see Details of [ProjectCluster()]):
#'     \itemize{
#'       \item person: \code{NoveltyP}, a conformal p-value (the share of
#'             training people at least as far from the map), \code{NoveltyQ}
#'             (Benjamini-Hochberg across the projected cohort) and
#'             \code{Flag_Outlier} (\code{NoveltyP <= novelty_alpha});
#'       \item cohort: \code{ProjectionFit$cohort_shift};
#'       \item group: \code{NoveltyGroups}, people who are unusual together.
#'     }
#'   \item Combines these with membership into \code{FitClass}.
#' }
#'
#' Row alignment is preserved without adding internal identifier columns to
#' either the projected data or public diagnostics.
#'
#' Missing data:
#' \itemize{
#'   \item Only rows with complete Z-scores are mapped to the SOM.
#'   \item Rows with missing Z-scores receive NA for SOM_Node, SOM_Distance,
#'         and the cluster label.
#' }
#'
#' @param object A fitted SOM cluster model.
#' @param data Data frame of new cases to project.
#' @param ClusterVariableName Optional name for the cluster column; defaults to
#'   \code{object$ClusterVariableName}. If that column already exists in \code{data}
#'   it is overwritten (with a message).
#' @param novelty_alpha Per-person outlier threshold (default 0.01):
#'   `Flag_Outlier` is `NoveltyP <= novelty_alpha`, independent of cohort size.
#'   Must be at most `group_screen_alpha`. Projected `NoveltyQ` is informational.
#' @param novelty_fdr Removed. Passing this argument errors; use `novelty_alpha`.
#' @param group_screen_alpha Per-person screen that feeds the group search
#'   (default 0.05): people with \code{NoveltyP <= group_screen_alpha} are
#'   \code{Flag_Unusual}. Pooling weakly unusual people is how a group can be
#'   detected even when no member is an individual outlier.
#' @param novelty_permutations Removed. Group spread is descriptive and no
#'   longer tested; passing this argument errors.
#' @param seed_novelty Seed for the Monte Carlo tests; the
#'   caller's random-number stream is left unchanged.
#' @param clear_membership_threshold Membership probability below which a
#'   person who is not an outlier is \code{Uncertain membership} (default
#'   0.70). Membership is not used to judge novelty.
#'
#' @return A list of class \code{"Project_SOMClust"} with components:
#'   \itemize{
#'     \item \code{vars_used}, \code{ClusterVariableName}
#'     \item \code{DataWithClusters}: \code{data} with only the requested
#'           cluster and projection-fit columns appended.
#'     \item \code{ProbFit}: list with \code{node} (training node-level
#'           posterior info), \code{individual} (projected cluster assignments
#'           and posterior-probability diagnostics), and probability plots.
#'     \item \code{ProjectionFit}: full-length map-fit diagnostics, cohort and
#'           cluster summaries, training-support violations, policy, and plots.
#'     \item \code{ModelInfo_SOM}, \code{ModelInfo_MClust}: references to the
#'           original model objects for convenience.
#'   }
#'
#' @examples
#' \donttest{
#' data("SimulatedPhenotypeData")
#' df_Training <- dplyr::filter(SimulatedPhenotypeData, .data$Cohort == "Training")
#' df_Projection <- dplyr::filter(SimulatedPhenotypeData, .data$Cohort == "Projection")
#' model <- CreateClusterModel_SOM_MClust(
#'   data = df_Training,
#'   variables = paste0("Var", 1:12),
#'   method = "finalize",
#'   final_k = 4,
#'   final_model = 1,
#'   som_xdim = 5,
#'   som_ydim = 5,
#'   stability_resamples = 2,
#'   Relabel = FALSE,
#'   candidate_min_nodes_per_cluster = NULL
#' )
#' projected <- ProjectCluster(object = model, data = df_Projection)
#' head(projected$ProbFit$individual)
#' projected$ProjectionFit$plots$projection_fit_class_bar
#' projected$ProjectionFit$cohort_shift
#' projected$NoveltyGroups$verdict
#' projected$ProjectionFit$plots$som_grid_map
#' projected$ProbFit$plots$individual_ProbAssignedDensity
#' }
#' @rdname ProjectCluster
#' @export
ProjectCluster.Pipeline_SOM_MClust <- function(
    object,
    data,
    ClusterVariableName = NULL,
    novelty_alpha = 0.01,
    novelty_fdr = lifecycle::deprecated(),
    clear_membership_threshold = 0.70,
    distance_reference = c("crossfit", "loo", "training"),
    group_screen_alpha = 0.05,
    novel_group_min_n = 10L,
    novelty_permutations = lifecycle::deprecated(),
    seed_novelty = 1L,
    new_df = lifecycle::deprecated(), ...
) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  if (!missing(novelty_permutations)) {
    stop("novelty_permutations was removed; group Spread is descriptive and no coherence test is used.", call. = FALSE)
  }
  if (!missing(novelty_fdr)) {
    stop("novelty_fdr was removed; use novelty_alpha for per-person outliers.", call. = FALSE)
  }
  if (lifecycle::is_present(new_df)) {
    lifecycle::deprecate_warn("21.18.0", "ProjectCluster(new_df)", "ProjectCluster(data)")
    data <- new_df
  }
  dots <- list(...)
  retired <- intersect(names(dots), c("far_distance_quantile", "high_dist_quantile", "low_prob_threshold"))
  .SOMRetiredThresholds(retired)
  if (length(dots)) {
    unknown <- names(dots)
    if (is.null(unknown)) unknown <- rep("<unnamed>", length(dots))
    unknown[!nzchar(unknown)] <- "<unnamed>"
    stop("Unknown SOM projection argument(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  }

  if (!requireNamespace("kohonen", quietly = TRUE)) {
    stop("Package 'kohonen' is required.")
  }
  if (!requireNamespace("dplyr", quietly = TRUE) ||
      !requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Packages 'dplyr' and 'ggplot2' are required.")
  }


  for (argument in c("novelty_alpha", "group_screen_alpha")) {
    value <- get(argument)
    if (!is.numeric(value) || length(value) != 1 || is.na(value) || value <= 0 || value >= 1) {
      stop(argument, " must be a single numeric value between 0 and 1.")
    }
  }
  if (!is.numeric(clear_membership_threshold) || length(clear_membership_threshold) != 1 ||
      is.na(clear_membership_threshold) || clear_membership_threshold < 0 || clear_membership_threshold > 1) {
    stop("clear_membership_threshold must be a single numeric value between 0 and 1.")
  }

  if (novelty_alpha > group_screen_alpha) {
    stop("novelty_alpha must be <= group_screen_alpha.", call. = FALSE)
  }
  distance_reference <- match.arg(distance_reference)
  vars_used <- object$vars_used
  if (is.null(ClusterVariableName)) {
    ClusterVariableName <- object$ClusterVariableName
  }


  missing_vars <- setdiff(vars_used, names(data))
  if (length(missing_vars) > 0) {
    stop(
      "data is missing required original training variable(s): ",
      paste(missing_vars, collapse = ", "),
      ". These variables are required so projected cohorts can be scaled and checked against the training range."
    )
  }

  training_variable_summary <- object$ModelInfo_SOM$ProjectionReference$training_variable_summary
  if (is.null(training_variable_summary)) {
    training_variable_summary <- object$ModelInfo_SOM$training_variable_summary
  }
  if (!is.null(training_variable_summary)) {
    out_of_range_summary <- training_variable_summary %>%
      dplyr::filter(.data$Variable %in% names(data)) %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        n_below_training_min = if (!is.numeric(data[[Variable]]) || is.na(min)) NA_integer_ else sum(data[[Variable]] < min, na.rm = TRUE),
        n_above_training_max = if (!is.numeric(data[[Variable]]) || is.na(max)) NA_integer_ else sum(data[[Variable]] > max, na.rm = TRUE),
        n_out_of_range = if (is.na(n_below_training_min) || is.na(n_above_training_max)) NA_integer_ else n_below_training_min + n_above_training_max,
        prop_out_of_range = if (is.na(n_out_of_range)) NA_real_ else n_out_of_range / sum(!is.na(data[[Variable]])),
        projected_min = if (!is.numeric(data[[Variable]]) || all(is.na(data[[Variable]]))) NA_real_ else min(data[[Variable]], na.rm = TRUE),
        projected_max = if (!is.numeric(data[[Variable]]) || all(is.na(data[[Variable]]))) NA_real_ else max(data[[Variable]], na.rm = TRUE)
      ) %>%
      dplyr::ungroup()
  } else {
    out_of_range_summary <- dplyr::tibble(
      Variable = vars_used,
      n_below_training_min = NA_integer_,
      n_above_training_max = NA_integer_,
      n_out_of_range = NA_integer_,
      prop_out_of_range = NA_real_,
      projected_min = NA_real_,
      projected_max = NA_real_
    )
  }

  out_of_range_vars <- out_of_range_summary %>%
    dplyr::filter(!is.na(.data$n_out_of_range), .data$n_out_of_range > 0) %>%
    dplyr::pull(.data$Variable)

  if (length(out_of_range_vars) > 0) {
    warning(
      "Projected data include values beyond the observed training range for: ",
      paste(out_of_range_vars, collapse = ", "),
      ". These cases are still mapped; review ProjectionFit$out_of_support."
    )
  }

  Flag_OutsideTrainingRange <- rep(FALSE, nrow(data))
  for (variable in out_of_range_vars) {
    bounds <- out_of_range_summary %>% dplyr::filter(.data$Variable == variable)
    values <- data[[variable]]
    Flag_OutsideTrainingRange <- Flag_OutsideTrainingRange |
      (!is.na(values) & (values < bounds$min[[1]] | values > bounds$max[[1]]))
  }

  # Stable row id ----------------------------------------------------------

  new_df_scidr <- .AddClusterRowID(data, "data")

  # Determine Z-score columns used in training -----------------------------

  ZScoreType_train <- object$ZScoreType
  ZScoreVars_used  <- object$ZScoreVars

  if (is.null(ZScoreVars_used)) {
    ZScoreVars_used <- paste0("Z_", vars_used)
  }

  # Z-score projection onto data -----------------------------------------

  if (!is.null(ZScoreType_train) && ZScoreType_train == "PreZScored") {

    missing_z <- setdiff(ZScoreVars_used, names(new_df_scidr))
    if (length(missing_z) > 0) {
      stop("data is missing required pre-zscored columns: ",
           paste(missing_z, collapse = ", "))
    }

    z_df_new <- new_df_scidr[, ZScoreVars_used, drop = FALSE]

    is_num_z <- vapply(z_df_new, is.numeric, logical(1))
    if (!all(is_num_z)) {
      stop("All PreZScored columns must be numeric. Non-numeric: ",
           paste(names(z_df_new)[!is_num_z], collapse = ", "))
    }

    complete_rows <- stats::complete.cases(z_df_new)
    if (!any(complete_rows)) {
      stop("No complete rows in data pre-zscored columns; cannot map to SOM.")
    }

    if (!identical(names(z_df_new), ZScoreVars_used)) {
      stop("Projected Z-score variable ordering does not match the training object.")
    }

    if (!identical(names(z_df_new), ZScoreVars_used)) {
      stop("Projected Z-score variable ordering does not match the training object.")
    }

    zmat_new <- as.matrix(z_df_new[complete_rows, , drop = FALSE])

  } else {

    if (!requireNamespace("SciDataReportR", quietly = TRUE)) {
      stop("SciDataReportR must be installed.")
    }

    Z_obj <- object$ZScoreObject
    if (is.null(Z_obj) || !"ZScoreObj" %in% class(Z_obj)) {
      stop("object$ZScoreObject must be a valid ZScoreObj from CreateClusterModel_SOM_MClust().")
    }

    z_proj <- SciDataReportR::ProjectZScore(
      data                 = new_df_scidr,
      variables          = vars_used,
      parameters         = Z_obj,
      ParameterInputType = "ZScoreObj",
      names_prefix       = "Z_"
    )

    z_df_new <- z_proj$ZScores

    missing_z <- setdiff(ZScoreVars_used, names(z_df_new))
    if (length(missing_z) > 0) {
      stop("Projected Z-scores are missing required columns: ",
           paste(missing_z, collapse = ", "))
    }

    z_df_new <- z_df_new[, ZScoreVars_used, drop = FALSE]

    complete_rows <- stats::complete.cases(z_df_new)
    if (!any(complete_rows)) {
      stop("No complete rows in data after Z-score projection; cannot map to SOM.")
    }

    zmat_new <- as.matrix(z_df_new[complete_rows, , drop = FALSE])
  }

  # Retrieve SOM / distance baselines from training ------------------------

  som_model <- object$ModelInfo_SOM$som_model

  SOMFit_train        <- object$ModelInfo_SOM$SOMFit
  dist_summary_train  <- SOMFit_train$distance_summary
  overall_mean        <- SOMFit_train$overall_mean
  overall_sd          <- SOMFit_train$overall_sd
  dist_by_cluster_tr  <- SOMFit_train$dist_by_cluster

  training_individual <- object$ProbFit$individual
  if (distance_reference == "crossfit" &&
      (!"SOM_Distance_CrossFit" %in% names(training_individual) ||
        !any(is.finite(training_individual$SOM_Distance_CrossFit)))) {
    message("Cross-fitted training distances are unavailable; using distance_reference = 'loo'.")
    distance_reference <- "loo"
  }
  if ("SOM_Distance_Training" %in% names(training_individual)) {
    training_individual$SOM_Distance <- training_individual$SOM_Distance_Training
  }
  if (distance_reference == "loo") {
    if (!"SOM_Distance_LOO" %in% names(training_individual)) {
      recovered <- tryCatch({
        z <- object$ZScoreObject$ZScores
        if (is.null(z)) z <- object$ModelInfo_SOM$som_model$data[[1]]
        if (is.null(z) && !is.null(object$DataWithClusters)) {
          if (identical(object$ZScoreType, "PreZScored")) {
            z <- object$DataWithClusters[, object$ZScoreVars, drop = FALSE]
          } else {
            z <- SciDataReportR::ProjectZScore(data = object$DataWithClusters,
              variables = object$vars_used, parameters = object$ZScoreObject,
              ParameterInputType = "ZScoreObj", names_prefix = "Z_")$ZScores
          }
        }
        if (is.null(z)) stop("Training scores unavailable")
        z <- as.matrix(z)
        complete <- which(!is.na(training_individual$SOM_Node))
        if (nrow(z) == nrow(training_individual)) z <- z[complete, , drop = FALSE]
        if (nrow(z) != length(complete)) stop("Training scores not aligned")
        result <- rep(NA_real_, nrow(training_individual))
        result[complete] <- .SOMLeaveOneOutDistances(z, object$ModelInfo_SOM$som_codes,
          training_individual$SOM_Node[complete])
        if (!identical(object$ModelInfo_SOM$distance_scale, "euclidean")) result <- result^2
        result
      }, error = function(e) NULL)
      if (is.null(recovered)) {
        distance_reference <- "training"
        message("LOO training distances cannot be recovered; using distance_reference = 'training'.")
      } else training_individual$SOM_Distance_LOO <- recovered
    }
    if (distance_reference == "loo") training_individual$SOM_Distance <- training_individual$SOM_Distance_LOO
  }
  if (distance_reference == "crossfit") {
    training_individual$SOM_Distance <- training_individual$SOM_Distance_CrossFit
  }
  reference_summary <- .SOMDistanceSummary(training_individual)
  dist_summary_train <- reference_summary$summary
  overall_mean <- reference_summary$mean
  overall_sd <- reference_summary$sd
  dist_by_cluster_tr <- reference_summary$by_cluster
  # Use held-out calibration by default. LOO updates a node mean but does not
  # remove the person from map training; it remains a legacy approximation.
  train_dist <- training_individual$SOM_Distance[is.finite(training_individual$SOM_Distance)]
  chance_rate <- .SOMChanceRate(group_screen_alpha, length(train_dist))
  training_novelty <- .SOMNoveltyColumns(.SOMTrainingConformalP(training_individual$SOM_Distance),
    novelty_alpha, group_screen_alpha)
  training_individual$Flag_Unusual <- training_novelty$Flag_Unusual
  # Map new data to SOM ----------------------------------------------------

  mapping <- kohonen::map(som_model, newdata = zmat_new)

  SOM_Node_new <- rep(NA_integer_, nrow(new_df_scidr))
  SOM_Node_new[complete_rows] <- mapping$unit.classif

  # Models fitted before SOM distances were reported on the Euclidean scale
  # keep kohonen's squared distances, so the training baselines still match.
  euclidean_distance <- identical(object$ModelInfo_SOM$distance_scale, "euclidean")
  SOM_Dist_new <- rep(NA_real_, nrow(new_df_scidr))
  SOM_Dist_new[complete_rows] <- if (euclidean_distance) {
    sqrt(mapping$distances)
  } else {
    mapping$distances
  }

  som_residuals <- .SOMResiduals(zmat_new, object$ModelInfo_SOM$som_codes,
    mapping$unit.classif, vars_used, new_df_scidr$.row_id[complete_rows])

  # Node-level info from training -----------------------------------------

  node_df <- object$ProbFit$node
  if (is.null(node_df)) {
    stop("object$ProbFit$node is missing; run CreateClusterModel_SOM_MClust() first.")
  }

  # Individual table with distance flags -----------------------------------

  individual_tbl <- dplyr::tibble(
    .row_id      = new_df_scidr$.row_id,
    SOM_Node     = SOM_Node_new,
    SOM_Distance = SOM_Dist_new
  ) %>%
    dplyr::left_join(.SOMNodeAssignments(node_df), by = c("SOM_Node" = "NodeID"))

  individual_tbl$NodeCluster <- individual_tbl$Cluster

  soft_projection <- .SOMSoftProjection(zmat_new, object$ModelInfo_SOM$som_codes, node_df,
    n_nodes = object$Specification$projection$soft_n_nodes %||% 3L,
    soft_kernel = object$Specification$projection$soft_kernel %||% "inverse",
    soft_bandwidth = object$Specification$projection$soft_bandwidth,
    margin_threshold = object$Specification$projection$boundary_margin_threshold %||% 0.20,
    entropy_threshold = object$Specification$projection$boundary_entropy_threshold %||% 0.60)
  individual_tbl$Cluster_Hard <- individual_tbl$Cluster
  individual_tbl$Cluster_Soft <- NA_integer_
  individual_tbl$SoftEntropy <- NA_real_
  individual_tbl$SoftMargin <- NA_real_
  individual_tbl$Flag_BoundaryParticipant <- NA
  individual_tbl$BoundaryReason <- NA_character_
  if (!is.null(soft_projection)) {
    individual_tbl$Cluster_Soft[complete_rows] <- soft_projection$cluster
    individual_tbl$SoftEntropy[complete_rows] <- soft_projection$entropy
    individual_tbl$SoftMargin[complete_rows] <- soft_projection$margin
    individual_tbl$Flag_BoundaryParticipant[complete_rows] <- soft_projection$boundary
    individual_tbl$BoundaryReason[complete_rows] <- soft_projection$reason
    for (j in seq_len(ncol(soft_projection$probability))) {
      individual_tbl[[paste0("SoftProb_", j)]] <- NA_real_
      individual_tbl[[paste0("SoftProb_", j)]][complete_rows] <- soft_projection$probability[, j]
    }
  }
  projection_assignment <- object$Specification$projection$assignment %||% "hard"
  individual_tbl$Cluster <- if (projection_assignment == "soft") individual_tbl$Cluster_Soft else individual_tbl$Cluster_Hard
  node_n <- node_df$NodeN
  if (is.null(node_n)) node_n <- tabulate(object$ProbFit$individual$SOM_Node, nrow(node_df))
  individual_tbl$NodeN <- node_n[match(individual_tbl$SOM_Node, node_df$NodeID)]
  individual_tbl$Flag_OnePersonNode <- individual_tbl$NodeN == 1L
  individual_tbl$MembershipProbability <- individual_tbl$max_prob
  if (projection_assignment == "soft" && !is.null(soft_projection)) {
    individual_tbl$MembershipProbability[complete_rows] <- apply(soft_projection$probability, 1, max)
  }
  individual_tbl <- .SOMReportedProbability(individual_tbl, projection_assignment)
  individual_tbl$Flag_NodeDisagreement <- individual_tbl$Cluster != individual_tbl$NodeCluster

  individual_tbl <- individual_tbl %>%
    dplyr::mutate(
      SOMDist_z_overall = if (is.finite(overall_sd) && overall_sd > 0)
        (SOM_Distance - overall_mean) / overall_sd else NA_real_,
      SOMDist_percentile_train = vapply(SOM_Distance, function(x) {
        if (is.na(x) || length(train_dist) == 0) NA_real_ else mean(train_dist <= x, na.rm = TRUE)
      }, numeric(1)),
      Flag_OutsideTrainingRange = Flag_OutsideTrainingRange
    ) %>%
    dplyr::left_join(
      dist_by_cluster_tr %>%
        dplyr::select(
          Cluster,
          train_mean_dist = mean,
          train_sd_dist   = sd,
          train_p90       = p90,
          train_p95       = p95,
          train_p99       = p99
        ),
      by = "Cluster"
    )

  # Person-level flags use fixed p-value thresholds; Q is informational only.
  novelty_columns <- .SOMNoveltyColumns(.SOMConformalP(individual_tbl$SOM_Distance, train_dist),
    novelty_alpha, group_screen_alpha)
  for (column in names(novelty_columns)) individual_tbl[[column]] <- novelty_columns[[column]]
  individual_tbl$Flag_BeyondTraining <- ifelse(is.finite(individual_tbl$SOM_Distance),
    individual_tbl$SOM_Distance > max(train_dist), NA)

  # Search the existing map at several unusual-profile thresholds, without refits.
  novelty <- .SOMNoveltyGroups(individual_tbl, zmat_new, complete_rows, object,
    novel_group_min_n, training_individual, chance_rate)
  sensitivity_levels <- c(.01, .05, .10)
  sensitivity_levels <- sensitivity_levels[sensitivity_levels >= novelty_alpha]
  novelty$screen_sensitivity <- dplyr::bind_rows(
    tibble::tibble(group_screen_alpha = numeric(), CandidateN = integer(),
      MemberN = integer(), Members = list()),
    lapply(sensitivity_levels, function(alpha) {
    screened <- novelty
    if (alpha != group_screen_alpha) {
      df_Individual <- individual_tbl
      df_Individual$Flag_Unusual <- df_Individual$NoveltyP <= alpha
      df_Training <- training_individual
      df_Training$Flag_Unusual <- .SOMTrainingConformalP(df_Training$SOM_Distance) <= alpha
      screened <- .SOMNoveltyGroups(df_Individual, zmat_new, complete_rows,
        object, novel_group_min_n, df_Training, .SOMChanceRate(alpha, length(train_dist)))
    }
    candidates <- screened$groups[screened$groups$Candidate, , drop = FALSE]
    members <- sort(unique(individual_tbl$.row_id[
      individual_tbl$.row_id %in% unlist(candidates$Members)]))
    tibble::tibble(group_screen_alpha = alpha, CandidateN = nrow(candidates),
      MemberN = length(members), Members = list(members))
  }))
  candidate_members <- unlist(novelty$groups$Members[novelty$groups$Candidate])
  individual_tbl$Flag_NewGroupMember <- ifelse(is.na(individual_tbl$SOM_Distance), NA,
    individual_tbl$.row_id %in% candidate_members)
  clear <- !is.na(individual_tbl$MembershipProbability) &
    individual_tbl$MembershipProbability >= clear_membership_threshold
  individual_tbl$FitClass <- .SOMFitClass(!is.na(individual_tbl$SOM_Distance),
    individual_tbl$Flag_Outlier, individual_tbl$Flag_NewGroupMember, clear)
  individual_tbl <- individual_tbl %>%
    dplyr::left_join(som_residuals$top, by = ".row_id")
  attr(individual_tbl$.row_id, "label") <- "Row ID"
  if (!is.null(object$id_var) && object$id_var %in% names(new_df_scidr)) {
    individual_tbl[[object$id_var]] <- new_df_scidr[[object$id_var]]
  }

  # DataWithClusters for projected data ------------------------------------

  DataWithClusters <- new_df_scidr

  if (ClusterVariableName %in% names(DataWithClusters)) {
    message("Column '", ClusterVariableName, "' already exists in data and will be overwritten.")
  }

  DataWithClusters[[ClusterVariableName]] <- individual_tbl$Cluster
  projection_columns <- c("NodeN", "Flag_OnePersonNode", "FitClass", "NoveltyP", "NoveltyQ",
    "Flag_Outlier", "Flag_Unusual", "Flag_BeyondTraining", "Flag_NewGroupMember", "Cluster_Hard", "Cluster_Soft", "SoftEntropy", "SoftMargin",
    "Flag_BoundaryParticipant", "BoundaryReason", grep("^SoftProb_", names(individual_tbl), value = TRUE))
  for (column in projection_columns) {
    if (column %in% names(individual_tbl)) DataWithClusters[[column]] <- individual_tbl[[column]]
  }

  # Frozen-SOM fit diagnostics for projected cases -------------------------

  somproj_tbl    <- individual_tbl
  somproj_non_na <- somproj_tbl[!is.na(somproj_tbl$SOM_Distance), ]

  train_node_occupancy <- SOMFit_train$node_occupancy %>%
    dplyr::mutate(cohort = "Training")

  proj_node_occupancy <- dplyr::tibble(
    NodeID = seq_len(nrow(object$ModelInfo_SOM$som_codes))
  ) %>%
    dplyr::left_join(
      as.data.frame(table(somproj_non_na$SOM_Node)) %>%
        dplyr::transmute(
          NodeID = as.integer(as.character(Var1)),
          n = as.integer(Freq)
        ),
      by = "NodeID"
    ) %>%
    dplyr::mutate(
      n = dplyr::if_else(is.na(.data$n), 0L, .data$n),
      cohort = "Projected"
    )

  all_nodes <- sort(unique(c(train_node_occupancy$NodeID, proj_node_occupancy$NodeID)))
  train_node_p <- train_node_occupancy %>%
    dplyr::right_join(dplyr::tibble(NodeID = all_nodes), by = "NodeID") %>%
    dplyr::mutate(n = dplyr::if_else(is.na(.data$n), 0L, .data$n)) %>%
    dplyr::arrange(.data$NodeID) %>%
    dplyr::pull(.data$n)
  proj_node_p <- proj_node_occupancy %>%
    dplyr::right_join(dplyr::tibble(NodeID = all_nodes), by = "NodeID") %>%
    dplyr::mutate(n = dplyr::if_else(is.na(.data$n), 0L, .data$n)) %>%
    dplyr::arrange(.data$NodeID) %>%
    dplyr::pull(.data$n)
  node_js <- .NodeOccupancyJSD(train_node_p, proj_node_p)

  training_mean_distance <- mean(train_dist, na.rm = TRUE)
  projected_mean_distance <- mean(somproj_non_na$SOM_Distance, na.rm = TRUE)
  training_median_distance <- stats::median(train_dist, na.rm = TRUE)
  projected_median_distance <- stats::median(somproj_non_na$SOM_Distance, na.rm = TRUE)

  distance_ratio <- projected_mean_distance / training_mean_distance
  phenotype_drift_index <- abs(log(distance_ratio))

  # Cohort level: is the projected cohort farther from the map, or placed
  # differently on it, than training?
  no_shift_benchmark <- if (distance_reference == "crossfit") {
    object$ModelInfo_SOM$ProjectionReference$crossfit$no_shift_benchmark
  } else NULL
  cohort_shift <- .SOMCohortShift(train_dist, somproj_non_na$SOM_Distance,
    somproj_non_na$NoveltyP, group_screen_alpha,
    training_individual$SOM_Node[!is.na(training_individual$SOM_Node)],
    somproj_non_na$SOM_Node, nrow(object$ModelInfo_SOM$som_codes),
    training_individual$Cluster[!is.na(training_individual$Cluster)],
    somproj_non_na$Cluster[!is.na(somproj_non_na$Cluster)], seed = seed_novelty,
    benchmark = no_shift_benchmark)

  benchmark_text <- if (all(is.finite(c(cohort_shift$NoShiftLow[1], cohort_shift$NoShiftHigh[1])))) {
    sprintf("fold no-shift range %.3f-%.3f", cohort_shift$NoShiftLow[1], cohort_shift$NoShiftHigh[1])
  } else "no matched fold benchmark available"
  cohort_verdict <- sprintf(paste0("Distance effect P(projected > training) = %.3f (%s); ",
    "node divergence = %.3f; cluster divergence = %.3f (prevalence test approximate)"),
    cohort_shift$EffectSize[1], benchmark_text, cohort_shift$EffectSize[4], cohort_shift$EffectSize[5])
  message(cohort_verdict, "; ", novelty$verdict)

  # Prevalence drift: divergence between training and projected phenotype
  # proportions (0 = identical, 1 = disjoint).
  cluster_levels <- sort(unique(stats::na.omit(c(
    training_individual$Cluster, somproj_non_na$Cluster))))
  cluster_js <- .NodeOccupancyJSD(
    tabulate(match(training_individual$Cluster, cluster_levels), length(cluster_levels)),
    tabulate(match(somproj_non_na$Cluster, cluster_levels), length(cluster_levels)))

  # Which variables the frozen map represents less well in the projected cohort.
  variable_reference <- object$ModelInfo_SOM$ProjectionReference$variable_contribution
  residual_reference <- "training residuals (no matching residual reference for loo or training)"
  if (distance_reference == "crossfit") {
    crossfit_summary <- object$ModelInfo_SOM$ProjectionReference$crossfit$variable_contribution
    if (!is.null(crossfit_summary)) {
      variable_reference <- crossfit_summary
      residual_reference <- "cross-fitted residuals"
    } else residual_reference <- "training residuals (cross-fitted residual summary unavailable)"
  }
  variable_drift <- .SOMVariableContribution(som_residuals, vars_used, data)
  if (!is.null(variable_reference) && euclidean_distance) {
    if (!"median_sq_residual" %in% names(variable_reference)) variable_reference$median_sq_residual <- NA_real_
    variable_drift <- variable_drift %>%
      dplyr::rename(proj_mean_residual = "mean_residual",
        proj_mean_sq_residual = "mean_sq_residual",
        proj_median_sq_residual = "median_sq_residual",
        proj_share_of_distance = "share_of_distance") %>%
      dplyr::left_join(variable_reference %>%
        dplyr::select("Variable", train_mean_residual = "mean_residual",
          train_mean_sq_residual = "mean_sq_residual",
          train_median_sq_residual = "median_sq_residual"), by = "Variable") %>%
      dplyr::mutate(
        median_sq_residual_ratio = .data$proj_median_sq_residual / .data$train_median_sq_residual,
        sq_residual_ratio = .data$proj_mean_sq_residual / .data$train_mean_sq_residual,
        excess_sq_residual = .data$proj_mean_sq_residual - .data$train_mean_sq_residual,
        share_of_excess = pmax(.data$excess_sq_residual, 0) /
          sum(pmax(.data$excess_sq_residual, 0))) %>%
      dplyr::arrange(dplyr::desc(.data$excess_sq_residual))
  }

  ProjectionDiagnostics <- dplyr::tibble(
    metric = c(
      "n_total",
      "n_complete",
      "n_missing",
      "training_mean_som_distance",
      "projected_mean_som_distance",
      "training_median_som_distance",
      "projected_median_som_distance",
      "mean_distance_ratio",
      "phenotype_drift_index",
      "outlier_n",
      "outlier_share",
      "unusual_share",
      "expected_unusual_share",
      "cluster_occupancy_js_divergence",
      "node_occupancy_js_divergence"
    ),
    value = c(
      nrow(new_df_scidr),
      sum(complete_rows),
      sum(!complete_rows),
      training_mean_distance,
      projected_mean_distance,
      training_median_distance,
      projected_median_distance,
      distance_ratio,
      phenotype_drift_index,
      sum(somproj_non_na$Flag_Outlier, na.rm = TRUE),
      mean(somproj_non_na$Flag_Outlier, na.rm = TRUE),
      mean(somproj_non_na$Flag_Unusual, na.rm = TRUE),
      chance_rate,
      cluster_js,
      node_js
    )
  )

  distance_compare_tbl <- dplyr::bind_rows(
    training_individual %>%
      dplyr::filter(!is.na(.data$SOM_Distance)) %>%
      dplyr::transmute(cohort = "Training", SOM_Distance = .data$SOM_Distance, Cluster = .data$Cluster),
    somproj_non_na %>%
      dplyr::transmute(cohort = "Projected", SOM_Distance = .data$SOM_Distance, Cluster = .data$Cluster)
  )

  p_dist_hist <- ggplot2::ggplot(
    somproj_non_na,
    ggplot2::aes(x = SOM_Distance)
  ) +
    ggplot2::geom_histogram(bins = 30) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "SOM distances (projected cases)",
      x     = "Distance to BMU (Z-score units)",
      y     = "Count"
    )

  p_train_proj_dist_density <- ggplot2::ggplot(
    distance_compare_tbl,
    ggplot2::aes(x = SOM_Distance, fill = cohort)
  ) +
    ggplot2::geom_density(alpha = 0.35) +
    .SciDataFillScale() +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Training vs projected SOM distance",
      x = "Distance to BMU (Z-score units)",
      y = "Density",
      fill = "Cohort"
    )

  qq_probs <- seq(0.01, 0.99, by = 0.01)
  qq_df <- dplyr::tibble(
    train_quantile = as.numeric(stats::quantile(train_dist, probs = qq_probs, na.rm = TRUE)),
    projected_quantile = as.numeric(stats::quantile(somproj_non_na$SOM_Distance, probs = qq_probs, na.rm = TRUE))
  )

  p_train_proj_dist_qq <- ggplot2::ggplot(
    qq_df,
    ggplot2::aes(x = .data$train_quantile, y = .data$projected_quantile)
  ) +
    ggplot2::geom_point() +
    ggplot2::geom_abline(slope = 1, intercept = 0) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Training vs projected SOM distance QQ plot",
      x = "Training SOM distance quantile",
      y = "Projected SOM distance quantile"
    )

  cluster_fit_summary <- somproj_non_na %>%
    dplyr::filter(!is.na(.data$Cluster)) %>%
    dplyr::group_by(.data$Cluster) %>%
    dplyr::summarise(
      n = dplyr::n(),
      mean_distance = mean(.data$SOM_Distance, na.rm = TRUE),
      median_distance = stats::median(.data$SOM_Distance, na.rm = TRUE),
      mean_probability = mean(.data$prob_assigned, na.rm = TRUE),
      median_probability = stats::median(.data$prob_assigned, na.rm = TRUE),
      mean_distance_percentile = mean(.data$SOMDist_percentile_train, na.rm = TRUE),
      median_distance_percentile = stats::median(.data$SOMDist_percentile_train, na.rm = TRUE),
      median_novelty_p = stats::median(.data$NoveltyP, na.rm = TRUE),
      prop_outlier = mean(.data$Flag_Outlier, na.rm = TRUE),
      prop_unusual = mean(.data$Flag_Unusual, na.rm = TRUE),
      prop_new_group = mean(.data$Flag_NewGroupMember, na.rm = TRUE),
      prop_uncertain = mean(.data$FitClass == "Uncertain membership", na.rm = TRUE),
      .groups = "drop"
    )

  p_projection_fit_class <- .ClusterFitClassPlot(somproj_non_na$FitClass)
  p_novelty_p <- .SOMNoveltyPPlot(somproj_non_na$NoveltyP, group_screen_alpha)
  p_outlier_by_cluster <- ggplot2::ggplot(cluster_fit_summary,
    ggplot2::aes(x = factor(.data$Cluster), y = .data$prop_unusual)) +
    ggplot2::geom_col() +
    ggplot2::geom_hline(yintercept = chance_rate, linetype = "dashed") +
    ggplot2::theme_bw() +
    ggplot2::labs(title = "Unusual projected profiles by cluster",
      subtitle = sprintf("Share with novelty p <= %s; dashed line = share expected by chance", group_screen_alpha),
      x = "Cluster", y = "Proportion")

  p_variable_drift <- if ("sq_residual_ratio" %in% names(variable_drift)) {
    ggplot2::ggplot(variable_drift, ggplot2::aes(
      x = .data$sq_residual_ratio,
      y = stats::reorder(.data$Label, .data$sq_residual_ratio))) +
      ggplot2::geom_col() +
      ggplot2::geom_vline(xintercept = 1, linetype = "dashed") +
      ggplot2::theme_bw() +
      ggplot2::labs(
        title = "Map misfit by variable: projected vs training",
        subtitle = "Mean squared residual from the best-matching unit; 1 = same as training",
        x = "Projected / training mean squared residual", y = NULL)
  } else {
    NULL
  }

  ProjectionFit <- list(
    individual = individual_tbl,
    summary = ProjectionDiagnostics,
    by_cluster = cluster_fit_summary,
    cohort_shift = cohort_shift,
    cohort_verdict = cohort_verdict,
    variable_drift = variable_drift,
    residuals = som_residuals$residuals,
    out_of_support = out_of_range_summary %>%
      dplyr::filter(!is.na(.data$n_out_of_range), .data$n_out_of_range > 0),
    policy = list(
    novelty = paste0("Conformal p-value: share of training ",
      switch(distance_reference, crossfit = "cross-fitted ", loo = "leave-one-out ", training = "in-sample "),
      "distances at least as large; outliers by NoveltyP <= novelty_alpha; NoveltyQ informational only"),
    residual_reference = residual_reference,
    no_shift_benchmark = if (is.null(no_shift_benchmark)) "unavailable for selected reference" else
      "descriptive cross-fitted fold-versus-remainder effect ranges; dependent folds",
    novelty_alpha = novelty_alpha,
    group_screen_alpha = group_screen_alpha,
    low_probability_threshold = clear_membership_threshold,
    distance_metric = if (euclidean_distance) {
      "Euclidean distance (Z-score units) to frozen SOM best-matching unit"
    } else {
      "squared Euclidean distance to frozen SOM best-matching unit"
    },
    range_policy = "Values beyond observed training minima or maxima are warned but mapped when complete"),
    plots = list(
      distance_hist = p_dist_hist,
      training_vs_projected_distance_density = p_train_proj_dist_density,
      training_vs_projected_distance_qq = p_train_proj_dist_qq,
      projection_fit_class_bar = p_projection_fit_class,
      novelty_p_hist = p_novelty_p,
      variable_drift = p_variable_drift,
      unusual_by_cluster = p_outlier_by_cluster
    )
  )

  # ProbFit for projected cases --------------------------------------------

  probability_columns <- unique(c(
    "NodeN", "Flag_OnePersonNode", "FitClass", "NoveltyP", "NoveltyQ", "Flag_Outlier",
    "Flag_Unusual", "Flag_BeyondTraining",
    "Flag_NewGroupMember",
    ".row_id", object$id_var, "SOM_Node", "model_number", "classes_number",
    grep("^prob_", names(individual_tbl), value = TRUE),
    "Cluster", "NodeCluster", "Flag_NodeDisagreement",
    "max_prob", "prob_assigned", "node_prob_assigned", "uncertainty", "Cluster_Hard", "Cluster_Soft",
    "SoftEntropy", "SoftMargin", "Flag_BoundaryParticipant", "BoundaryReason",
    grep("^SoftProb_", names(individual_tbl), value = TRUE)
  ))
  probability_individual <- individual_tbl[, intersect(
    probability_columns, names(individual_tbl)), drop = FALSE]
  probability_plot_data <- probability_individual %>%
    dplyr::filter(!is.na(.data$Cluster), is.finite(.data$prob_assigned)) %>%
    dplyr::mutate(Cluster = factor(.data$Cluster))
  individual_ProbAssignedDensity <- .SOMAssignedProbabilityPlot(
    probability_plot_data)

  ProbFit <- list(
    node       = node_df,
    individual = probability_individual,
    plots      = list(
      individual_ProbAssignedDensity = individual_ProbAssignedDensity
    )
  )

  # Place projected cases on the frozen SOM grid, which is this pipeline's
  # native review space, so the map is comparable with the training figures.
  grid_points <- as.data.frame(object$ModelInfo_SOM$som_grid$pts)
  names(grid_points)[seq_len(min(2L, ncol(grid_points)))] <-
    c("SOM_X", "SOM_Y")[seq_len(min(2L, ncol(grid_points)))]
  grid_points$SOM_Node <- seq_len(nrow(grid_points))
  assignment_data <- dplyr::left_join(
    individual_tbl, grid_points, by = "SOM_Node")
  if (all(c("SOM_X", "SOM_Y") %in% names(assignment_data))) {
    ProjectionFit$plots$som_grid_map <- PlotClusterMap(
      dplyr::filter(assignment_data, !is.na(.data$SOM_X), !is.na(.data$SOM_Y)),
      "SOM_X", "SOM_Y", "Cluster",
      title = "Projected cases on the frozen SOM grid",
      subtitle = "Points are jittered within their best-matching unit",
      xlab = "SOM x", ylab = "SOM y") +
      ggplot2::geom_jitter(width = 0.12, height = 0.12, alpha = 0.65)
  }
  # aweSOM requires an SOM object carrying data and BMU assignments with the
  # same row count. This shallow copy is a display view only; the fitted SOM
  # remains frozen in the model object.
  if (requireNamespace("aweSOM", quietly = TRUE) && any(complete_rows)) {
    projection_som <- som_model
    projection_som$data[[1]] <- zmat_new
    projection_som$unit.classif <- mapping$unit.classif
    projection_som$distances <- mapping$distances
    projected_data <- as.data.frame(new_df_scidr[complete_rows, vars_used, drop = FALSE])
    superclass <- node_df$Cluster
    ProjectionFit$plots$Circular <- aweSOM::aweSOMplot(
      projection_som, type = "Circular", data = projected_data,
      variables = vars_used, superclass = superclass)
    ProjectionFit$plots$Line <- aweSOM::aweSOMplot(
      projection_som, type = "Line", data = projected_data,
      variables = vars_used, superclass = superclass)
    ProjectionFit$plots$Cloud <- aweSOM::aweSOMplot(
      projection_som, type = "Cloud", data = projected_data,
      variables = c("None", vars_used), superclass = superclass,
      cloudSeed = 93421L)
  }

  training_node_n <- tabulate(object$ProbFit$individual$SOM_Node, nrow(node_df))
  training_singleton_share <- sum(training_node_n == 1L) / sum(training_node_n)
  ProjectionFit$summary <- dplyr::bind_rows(ProjectionFit$summary,
    tibble::tibble(metric = c("one_person_node_share", "rough_expected_rate_unfamiliar_profiles"),
      value = c(mean(individual_tbl$Flag_OnePersonNode[complete_rows]), training_singleton_share)))
  out <- list(
    NoveltyGroups = novelty,
    vars_used        = vars_used,
    ClusterVariableName      = ClusterVariableName,
    DataWithClusters = DataWithClusters,
    ProbFit          = ProbFit,
    ProjectionFit    = ProjectionFit,
    ModelInfo        = object$ModelInfo_MClust,
    ModelInfo_SOM    = object$ModelInfo_SOM,
    ModelInfo_MClust = object$ModelInfo_MClust
  )

  out$Specification <- list(projection = list(distance_reference = distance_reference,
    novelty_alpha = novelty_alpha, group_screen_alpha = group_screen_alpha,
    chance_unusual_rate = chance_rate,
    seed_novelty = seed_novelty,
    clear_membership_threshold = clear_membership_threshold,
    novel_group_min_n = novel_group_min_n,
    membership_probability = if (projection_assignment == "soft") "max(SoftProb_*)" else "max_prob"))
  class(out) <- c("Project_SOMClust", class(out))
  out
}

#' @description Compatibility wrapper for [ProjectCluster()].
#' @rdname ProjectCluster
#' @param ... Arguments passed to [ProjectCluster()].
#' @export
Project_SOMClust <- function(...) {
  ProjectCluster(...)
}

#' @description Deprecated alias for [ProjectCluster()].
#' @rdname ProjectCluster
#' @export
ProjectSOMCluster <- function(...) {
  lifecycle::deprecate_warn("20.25.0", "ProjectSOMCluster()",
    "ProjectCluster()")
  ProjectCluster(...)
}

.SOMLeaveOneOutDistances <- function(zmat, codes, nodes) {
  hits <- tabulate(nodes, nrow(codes))
  vapply(seq_len(nrow(zmat)), function(i) {
    node <- nodes[i]
    other <- setdiff(seq_len(nrow(codes)), node)
    alternative <- if (length(other)) min(sqrt(rowSums(sweep(codes[other, , drop = FALSE], 2, zmat[i, ], "-")^2))) else Inf
    if (hits[node] == 1L) return(alternative)
    adjusted <- (hits[node] * codes[node, ] - zmat[i, ]) / (hits[node] - 1L)
    min(sqrt(sum((zmat[i, ] - adjusted)^2)), alternative)
  }, numeric(1))
}

# Histogram of novelty p-values: roughly flat when the projected cohort looks
# like training, piled up near 0 when it does not.
.SOMNoveltyPPlot <- function(p, alpha) {
  df <- dplyr::tibble(NoveltyP = p[!is.na(p)])
  ggplot2::ggplot(df, ggplot2::aes(x = .data$NoveltyP)) +
    ggplot2::geom_histogram(breaks = seq(0, 1, by = 0.05), colour = "white") +
    ggplot2::geom_hline(yintercept = nrow(df) / 20, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = alpha, colour = "#C92A2A") +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::theme_bw() +
    ggplot2::labs(title = "Novelty p-values of projected participants",
      subtitle = "Flat (dashed line) if the cohort resembles training; a spike near 0 means people far from the map",
      x = "Novelty p-value (share of training people at least as far from the map)", y = "Count")
}
