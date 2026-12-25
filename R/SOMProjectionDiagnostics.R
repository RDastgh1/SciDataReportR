#' Resolve frozen SOM projection settings, including legacy Gaussian bandwidth
#' @param object Fitted SOM model.
#' @return A list with assignment, soft_n_nodes, soft_kernel, soft_bandwidth,
#'   boundary_margin_threshold and boundary_entropy_threshold. Missing legacy
#'   Gaussian bandwidth is recovered from retained training scores or raw
#'   training data with frozen preprocessing only, never projected people.
#' @noRd
.SOMProjectionSettings <- function(object) {
  settings <- object$Specification$projection
  settings$assignment <- settings$assignment %||% "hard"
  settings$soft_n_nodes <- settings$soft_n_nodes %||% 3L
  settings$soft_kernel <- settings$soft_kernel %||% "inverse"
  settings$boundary_margin_threshold <- settings$boundary_margin_threshold %||% .20
  settings$boundary_entropy_threshold <- settings$boundary_entropy_threshold %||% .60
  if (settings$soft_kernel == "gaussian" && is.null(settings[["soft_bandwidth"]])) {
    distance <- object$DataWithClusters[["SOM_Distance_Training"]]
    if (is.null(distance)) {
      raw_distance <- object$ModelInfo_SOM$som_model$distances
      if (is.numeric(raw_distance)) distance <- sqrt(raw_distance)
    }
    if (!length(distance) || !any(is.finite(distance))) {
      zmat <- .SOMTrainingMatrix(object)
      if (!is.null(zmat)) {
        zmat <- as.matrix(zmat)
        zmat <- zmat[stats::complete.cases(zmat), , drop = FALSE]
        if (nrow(zmat)) {
          codes <- object$ModelInfo_SOM$som_codes
          d2 <- pmax(outer(rowSums(zmat^2), rowSums(codes^2), "+") - 2 * tcrossprod(zmat, codes), 0)
          distance <- sqrt(apply(d2, 1, min))
        }
      }
    }
    if (!length(distance) || !any(is.finite(distance))) {
      stop("Gaussian soft_bandwidth is missing and cannot be recovered from training; restore the fitted training bandwidth in Specification$projection$soft_bandwidth.", call. = FALSE)
    }
    settings$soft_bandwidth <- stats::median(distance[is.finite(distance)])
    if (settings$soft_bandwidth <= 0) settings$soft_bandwidth <- 1
  }
  settings
}

#' Shared training and projection boundary summaries
#' @param individual Individual table with soft margin, entropy, flags and reasons.
#' @param margin_threshold Saved margin threshold.
#' @param entropy_threshold Saved entropy threshold.
#' @return A list with boundary_summary (BoundaryReason, N, Share) and
#'   boundary_threshold_grid (margin, entropy, BoundaryPct). BoundaryPct is a
#'   0-1 share. The original 15 rows retain their order; an absent model-threshold
#'   pair is appended once. Unavailable probability diagnostics have NA shares.
#' @noRd
.SOMBoundaryTables <- function(individual, margin_threshold, entropy_threshold) {
  valid <- is.finite(individual$SoftMargin) & is.finite(individual$SoftEntropy)
  reasons <- c("margin only", "entropy only", "both", "not boundary")
  reason <- ifelse(is.na(individual$BoundaryReason[valid]), "not boundary",
    c(low_margin = "margin only", high_entropy = "entropy only", both = "both")[individual$BoundaryReason[valid]])
  df_Summary <- tibble::tibble(BoundaryReason = reasons,
    N = as.integer(table(factor(reason, levels = reasons)))) %>%
    dplyr::mutate(Share = if (sum(.data$N)) .data$N / sum(.data$N) else NA_real_)
  df_Grid <- expand.grid(Margin = c(.10, .15, .20, .25, .30),
    Entropy = c(.50, .60, .70)) %>% dplyr::as_tibble()
  if (!any(df_Grid$Margin == margin_threshold & df_Grid$Entropy == entropy_threshold)) {
    df_Grid <- dplyr::bind_rows(df_Grid, tibble::tibble(Margin = margin_threshold, Entropy = entropy_threshold))
  }
  df_Grid$BoundaryPct <- vapply(seq_len(nrow(df_Grid)), function(i) {
    if (!any(valid)) return(NA_real_)
    mean(individual$SoftMargin[valid] < df_Grid$Margin[i] |
      individual$SoftEntropy[valid] > df_Grid$Entropy[i])
  }, numeric(1))
  list(boundary_summary = df_Summary, boundary_threshold_grid = df_Grid)
}

#' Numeric boundary diagnostics for complete probability-bearing people
#' @param individual Row-aligned individual table.
#' @return Named numeric vector: boundary_share, mean_entropy, median_entropy,
#'   mean_margin and median_margin; NA when no soft diagnostics are available.
#' @noRd
.SOMBoundaryMetrics <- function(individual) {
  valid <- is.finite(individual$SoftMargin) & is.finite(individual$SoftEntropy)
  if (!any(valid)) return(stats::setNames(rep(NA_real_, 5L),
    c("boundary_share", "mean_entropy", "median_entropy", "mean_margin", "median_margin")))
  c(boundary_share = mean(individual$Flag_BoundaryParticipant[valid]),
    mean_entropy = mean(individual$SoftEntropy[valid]),
    median_entropy = stats::median(individual$SoftEntropy[valid]),
    mean_margin = mean(individual$SoftMargin[valid]),
    median_margin = stats::median(individual$SoftMargin[valid]))
}

#' Restore absent training soft diagnostics without changing retained values
#' @param object Frozen fitted model.
#' @param individual Training table requiring backward-compatible diagnostics.
#' @param settings Resolved saved projection settings.
#' @return Training table with absent soft/boundary/membership fields filled
#'   from training only. Existing columns, cluster assignments and distances
#'   are preserved. Unrecoverable optional diagnostics remain NA.
#' @noRd
.SOMTrainingDiagnostics <- function(object, individual, settings) {
  required <- c("SoftEntropy", "SoftMargin", "Flag_BoundaryParticipant", "BoundaryReason", "MembershipProbability")
  if (all(required %in% names(individual))) return(individual)
  zmat <- .SOMTrainingMatrix(object)
  complete <- which(!is.na(individual$SOM_Node))
  soft <- NULL
  if (!is.null(zmat)) {
    zmat <- as.matrix(zmat)
    if (nrow(zmat) == nrow(individual)) zmat <- zmat[complete, , drop = FALSE]
    if (nrow(zmat) == length(complete)) {
      soft <- .SOMSoftProjection(zmat, object$ModelInfo_SOM$som_codes, object$ModelFit$node,
        n_nodes = settings$soft_n_nodes, soft_kernel = settings$soft_kernel,
        soft_bandwidth = settings$soft_bandwidth, margin_threshold = settings$boundary_margin_threshold,
        entropy_threshold = settings$boundary_entropy_threshold)
    }
  }
  values <- list(SoftEntropy = rep(NA_real_, nrow(individual)), SoftMargin = rep(NA_real_, nrow(individual)),
    Flag_BoundaryParticipant = rep(NA, nrow(individual)), BoundaryReason = rep(NA_character_, nrow(individual)),
    MembershipProbability = rep(NA_real_, nrow(individual)))
  if (!is.null(soft)) {
    values$SoftEntropy[complete] <- soft$entropy
    values$SoftMargin[complete] <- soft$margin
    values$Flag_BoundaryParticipant[complete] <- soft$boundary
    values$BoundaryReason[complete] <- soft$reason
    values$MembershipProbability[complete] <- if (settings$assignment == "soft") {
      apply(soft$probability, 1, max)
    } else individual$NodeProbMax[complete]
    for (j in seq_len(ncol(soft$probability))) {
      name <- paste0("SoftProb_", j)
      if (!name %in% names(individual)) {
        individual[[name]] <- NA_real_
        individual[[name]][complete] <- soft$probability[, j]
      }
    }
  }
  for (name in required) if (!name %in% names(individual)) individual[[name]] <- values[[name]]
  individual
}

#' Boundary metrics grouped by the reported cluster
#' @param individual Individual table with reported Cluster and soft diagnostics.
#' @return Tibble with Cluster, boundary_share, mean_entropy, median_entropy,
#'   mean_margin and median_margin. Empty inputs retain this schema.
#' @noRd
.SOMBoundaryByCluster <- function(individual) {
  df_Empty <- tibble::tibble(Cluster = integer(), boundary_share = numeric(),
    mean_entropy = numeric(), median_entropy = numeric(), mean_margin = numeric(), median_margin = numeric())
  dplyr::bind_rows(df_Empty, lapply(sort(unique(stats::na.omit(individual$Cluster))), function(cluster) {
    values <- .SOMBoundaryMetrics(individual[individual$Cluster %in% cluster, ])
    dplyr::bind_cols(tibble::tibble(Cluster = cluster), tibble::as_tibble_row(values))
  }))
}

#' Recover retained training scores using frozen preprocessing only
#' @param object Saved SOM model.
#' @return Training matrix from retained scores/map data or the saved training
#'   data transformed with frozen parameters; NULL when unavailable.
#' @noRd
.SOMTrainingMatrix <- function(object) {
  if (identical(object$Specification$preprocessing$ZScoreType, "PreZScored")) {
    vars_Z <- object$ZScoreVars
    zmat <- object$ModelInfo_SOM$som_model$data[[1]]
    if (!length(vars_Z)) return(NULL)
    if (!length(zmat) || !all(vars_Z %in% colnames(zmat)))
      zmat <- object$DataWithClusters
    if (!all(vars_Z %in% colnames(zmat))) return(NULL)
    return(as.matrix(zmat[, vars_Z, drop = FALSE]))
  }
  zmat <- object$ZScoreObject$ZScores
  if (is.null(zmat)) zmat <- object$ModelInfo_SOM$som_model$data[[1]]
  if (is.null(zmat) && !is.null(object$DataWithClusters)) {
    zmat <- tryCatch({
      ZScore_Project(data = object$DataWithClusters, variables = object$vars_used,
        parameters = object$ZScoreObject, ParameterInputType = "ZScoreObj", names_prefix = "Z_")$ZScores
    }, error = function(e) NULL)
  }
  if (is.null(zmat)) NULL else as.matrix(zmat)
}
