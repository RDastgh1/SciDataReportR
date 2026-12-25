# Parameter-only scorers are shared by masked projection and portable exports.
# Keep extraction explicit: recursively pruning a fitted engine can retain data
# in calls, attributes, environments or diagnostic objects.
.ClusterParameterMatrix <- function(x) {
  x <- as.matrix(x)
  rownames(x) <- NULL
  x
}

.ClusterScalingParameters <- function(x) {
  if (is.null(x)) return(NULL)
  df_Parameters <- x$Parameters
  df_Parameters <- df_Parameters[, intersect(c("Variable", "N", "Mean", "SD"), names(df_Parameters)), drop = FALSE]
  rownames(df_Parameters) <- NULL
  list(Parameters = df_Parameters, Center = x$Center, Scale = x$Scale)
}

.ClusterGaussianParameters <- function(fit) {
  parameters <- fit$parameters
  means <- matrix(parameters$mean, ncol = length(parameters$pro))
  d <- nrow(means)
  k <- ncol(means)
  variance <- parameters$variance
  sigma <- variance$sigma
  if (is.null(sigma)) {
    if (!is.null(variance$sigmasq)) {
      sigma <- array(0, c(d, d, k))
      for (j in seq_len(k)) sigma[, , j] <- diag(rep(variance$sigmasq, length.out = k)[j], d)
    } else if (!is.null(variance$scale) && !is.null(variance$shape)) {
      sigma <- mclust::decomp2sigma(d = d, G = k, scale = variance$scale,
        shape = variance$shape, orientation = variance$orientation)
    } else if (!is.null(variance$Sigma)) {
      sigma <- array(variance$Sigma, c(d, d, k))
    } else stop("Cannot reconstruct the fitted Gaussian covariance parameterization.", call. = FALSE)
  }
  if (length(dim(sigma)) == 2L) sigma <- array(sigma, c(d, d, k))
  list(mean = unname(means), sigma = unname(sigma), pro = unname(parameters$pro),
    modelName = fit$modelName)
}

.ClusterProjectionParameters <- function(object) {
  if (!is.null(object$ProjectionParameters)) return(object$ProjectionParameters)
  pipeline <- grep("^Pipeline_", class(object), value = TRUE)[1L]
  if (is.na(pipeline)) stop("A finalized clustering model is required.", call. = FALSE)
  prep <- object$Specification$preprocessing
  som <- !is.null(object$ModelInfo_SOM)
  settings <- object$Specification$projection %||% list()
  vars_Used <- object$vars_used
  labels <- object$Specification$variable_labels %||% stats::setNames(
    vapply(vars_Used, function(v) .ClusterVariableLabel(object$DataWithClusters, v), character(1)), vars_Used)
  out <- list(pipeline = pipeline, variables = vars_Used, labels = labels,
    ClusterVariableName = object$ClusterVariableName, id_var = object$id_var, settings = settings,
    scaling = .ClusterScalingParameters(if (som) object$ZScoreObject else prep$ZScoreObject),
    scaling_type = if (som) prep$ZScoreType else prep$Scaling,
    seed = object$Specification$seed, seeds = object$Specification$seeds,
    selected = object$Specification$selected, som = som)
  if (is.null(out$scaling_type)) out$scaling_type <- if (is.null(out$scaling)) "None" else "ZScoreObj"
  # Projection caches are not scoring parameters, and may contain recovery rows.
  out$settings$masked_variables <- out$settings$observed_variables <- NULL
  if (som) {
    out$codes <- .ClusterParameterMatrix(object$ModelInfo_SOM$som_codes)
    out$z_variables <- object$ZScoreVars
    node <- object$ModelFit$node
    keep <- c("NodeID", "Cluster", "NodeN", "NodeProbMax", "NodeProbAssigned", "NodeUncertainty",
      grep("^NodeProb_[0-9]+$", names(node), value = TRUE))
    out$nodes <- as.data.frame(node[, intersect(keep, names(node)), drop = FALSE])
    if (is.null(out$nodes$NodeN)) out$nodes$NodeN <- tabulate(object$DataWithClusters$SOM_Node, nrow(out$nodes))
    rownames(out$nodes) <- NULL
    out$clusters <- sort(unique(out$nodes$Cluster))
    out$grid <- object$ModelInfo_SOM$som_model$grid
    out$review_basis <- .ClusterSOMReviewBasis(object)
    out$probabilistic <- identical(pipeline, "Pipeline_SOM_MClust")
    if (out$probabilistic) {
      info <- object$ModelInfo_MClust
      fit <- info$mixture_models[[info$best_fit_name]]$model
      if (is.list(fit) && !is.null(fit$parameters)) out$node_model <- list(gaussian = .ClusterGaussianParameters(fit))
    } else if (pipeline == "Pipeline_SOM_KMeans") {
      info <- object$ModelInfo_KMeans
      out$node_model <- list(centers = .ClusterParameterMatrix(info$kmeans_model$centers),
        whitening = info$Whitening[c("center", "covariance", "transform", "inverse_transform", "variables")])
    } else if (pipeline == "Pipeline_SOM_Hierarchical") {
      info <- object$ModelInfo_Hierarchical
      out$node_model <- list(medoids = .ClusterParameterMatrix(info$medoids), distance = info$distance)
    } else {
      info <- object$ModelInfo_HDBSCAN
      out$node_model <- list(cores = out$codes[info$node_cluster > 0L, , drop = FALSE],
        core_clusters = unname(info$node_cluster[info$node_cluster > 0L]), minPts = info$final_minPts)
    }
    if (!out$probabilistic) out$settings$assignment <- "hard"
    return(out)
  }
  info <- object[[.ClusterNativeInfo(object)]] %||% object$ModelInfo
  if (grepl("MClust$", pipeline)) out$gaussian <- .ClusterGaussianParameters(info$mclust_model)
  if (grepl("KMeans$", pipeline)) out$centers <- .ClusterParameterMatrix(info$kmeans_model$centers)
  if (pipeline == "Pipeline_Hierarchical") {
    out$medoids <- .ClusterParameterMatrix(info$medoids)
    out$distance <- info$distance
  }
  if (pipeline == "Pipeline_Gower_PAM") {
    out$medoids <- info$medoids[, vars_Used, drop = FALSE]
    rownames(out$medoids) <- NULL
    out$gower <- info$GowerSpecification[vars_Used]
  }
  if (pipeline == "Pipeline_HDBSCAN") {
    rows <- which(info$core_clusters > 0L)
    out$cores <- .ClusterParameterMatrix(info$core_points[rows, , drop = FALSE])
    out$core_clusters <- unname(info$core_clusters[rows])
    out$support_thresholds <- info$support_thresholds
    out$minPts <- info$final_minPts
  }
  if (pipeline == "Pipeline_LatentClass") {
    out$lca <- list(P = unname(info$lca_model$P), probs = lapply(info$lca_model$probs, unname))
    out$levels <- prep$levels
  }
  if (grepl("PCA_", pipeline)) {
    pca <- prep$PCAObject
    vars_PC <- prep$PCVariables
    out$pca <- list(weights = as.matrix(pca$pcaresults$weights)[vars_Used, vars_PC, drop = FALSE],
      loadings = as.matrix(unclass(pca$pcaresults$loadings))[vars_Used, vars_PC, drop = FALSE],
      scale = pca$ScaleParams[c("means", "sds", "center", "scale")])
  }
  if (pipeline == "Pipeline_MCA_MClust") {
    fit <- prep$MCAObject$mcaresults
    internal_levels <- lapply(fit$call$X[vars_Used], levels)
    out$mca <- list(levels = prep$categorical_levels, internal_levels = internal_levels,
      masses = unname(fit$call$marge.col),
      weights = unname(fit$svd$V[, seq_along(prep$MCAVariables), drop = FALSE]),
      item = rep(vars_Used, lengths(internal_levels)))
  }
  out$probabilistic <- !is.null(out$gaussian) || !is.null(out$lca)
  out$clusters <- if (!is.null(out$cores)) sort(unique(c(0L, out$core_clusters))) else
    seq_len(if (!is.null(out$gaussian)) length(out$gaussian$pro) else
      if (!is.null(out$lca)) length(out$lca$P) else nrow(out$centers %||% out$medoids))
  out
}

.ClusterSOMReviewBasis <- function(object) {
  x <- .SOMTrainingMatrix(object)
  if (is.null(x) || ncol(x) < 3L) return(NULL)
  x <- x[rowSums(!is.finite(x)) == 0L, , drop = FALSE]
  if (nrow(x) < 4L) return(NULL)
  tryCatch({
    df_Training <- as.data.frame(x)
    names(df_Training) <- paste0("SOMVariable", seq_len(ncol(x)))
    pca <- PCA_CreateObject(df_Training, names(df_Training), Mode = "omics", backend = "prcomp",
      rotate = "none", center = TRUE, scale = FALSE, n_components = 3L, Relabel = FALSE)
    list(PCAObject = list(pcaresults = pca$pcaresults[c("weights", "loadings")], ScaleParams = pca$ScaleParams),
      order = order(vapply(pca$Scores, stats::var, numeric(1)), decreasing = TRUE),
      eigenvalues = pca$pcaresults$values, variables = names(df_Training))
  }, error = function(error) NULL)
}

.ClusterObservedMatrix <- function(parameters, data, observed) {
  columns <- if (identical(parameters$scaling_type, "PreZScored") && parameters$som)
    parameters$z_variables[match(observed, parameters$variables)] else observed
  if (!nrow(data) || all(rowSums(is.na(data[, columns, drop = FALSE])) > 0L))
    return(matrix(NA_real_, nrow(data), length(observed), dimnames = list(NULL, observed)))
  if (identical(parameters$scaling_type, "PreZScored") && parameters$som) {
    columns <- parameters$z_variables[match(observed, parameters$variables)]
    x <- as.matrix(data[, columns, drop = FALSE])
  } else if (is.null(parameters$scaling) || isTRUE(parameters$scaling_type %in% c("None", "PreZScored"))) {
    x <- as.matrix(data[, observed, drop = FALSE])
  } else {
    x <- as.matrix(ZScore_Project(data, variables = observed, parameters = parameters$scaling,
      ParameterInputType = "ZScoreObj", RetainLabels = FALSE, RenameLabels = FALSE)$ZScores)
  }
  colnames(x) <- observed
  x
}

.ClusterLeastSquares <- function(x, loadings) {
  decomposition <- svd(loadings)
  keep <- decomposition$d > max(decomposition$d, 0) * max(dim(loadings)) * .Machine$double.eps
  inverse <- if (any(keep)) decomposition$v[, keep, drop = FALSE] %*%
    (t(decomposition$u[, keep, drop = FALSE]) / decomposition$d[keep]) else
      matrix(0, ncol(loadings), nrow(loadings))
  list(scores = x %*% t(inverse), rank = sum(keep))
}

.ClusterGaussianScore <- function(x, gaussian, dimensions = seq_len(ncol(x))) {
  means <- gaussian$mean[dimensions, , drop = FALSE]
  k <- ncol(means)
  log_joint <- distance <- matrix(NA_real_, nrow(x), k)
  for (j in seq_len(k)) {
    covariance <- matrix(gaussian$sigma[dimensions, dimensions, j, drop = FALSE], length(dimensions))
    root <- chol(covariance)
    centered <- sweep(x, 2L, means[, j], "-")
    standardized <- backsolve(root, t(centered), transpose = TRUE)
    distance[, j] <- colSums(standardized^2)
    log_joint[, j] <- log(gaussian$pro[j]) - .5 * (length(dimensions) * log(2 * pi) +
      2 * sum(log(diag(root))) + distance[, j])
  }
  largest <- apply(log_joint, 1L, max)
  posterior <- exp(log_joint - largest)
  normalizer <- rowSums(posterior)
  posterior <- posterior / normalizer
  cluster <- max.col(posterior, ties.method = "first")
  list(cluster = cluster, probability = posterior, main = -(largest + log(normalizer)),
    distance = sqrt(distance[cbind(seq_len(nrow(x)), cluster)]))
}

.ClusterPrototypeScore <- function(x, centers, distance = "euclidean", random_ties = FALSE) {
  distances <- .HierarchicalMedoidDistances(x, centers, distance)
  if (random_ties) {
    squared <- vapply(seq_len(nrow(centers)), function(j)
      rowSums(sweep(x, 2L, centers[j, ], "-")^2), numeric(nrow(x)))
    cluster <- max.col(-matrix(squared, nrow(x), nrow(centers)))
  } else cluster <- max.col(-distances, ties.method = "first")
  list(cluster = cluster, main = apply(distances, 1L, min), distances = distances)
}

.ClusterLatentScore <- function(parameters, data, observed) {
  coded <- lapply(observed, function(v) match(as.character(data[[v]]), parameters$levels[[v]]))
  valid <- Reduce(`&`, lapply(coded, function(x) !is.na(x)))
  posterior <- matrix(NA_real_, nrow(data), length(parameters$lca$P))
  main <- rep(NA_real_, nrow(data))
  for (i in which(valid)) {
    joint <- log(parameters$lca$P)
    for (j in seq_along(observed)) joint <- joint + log(parameters$lca$probs[[observed[j]]][, coded[[j]][i]])
    largest <- max(joint)
    posterior[i, ] <- exp(joint - largest) / sum(exp(joint - largest))
    main[i] <- -(largest + log(sum(exp(joint - largest))))
  }
  list(probability = posterior, main = main, valid = valid)
}

.ClusterSOMScore <- function(parameters, x, observed) {
  codes <- parameters$codes[, match(observed, parameters$variables), drop = FALSE]
  mapped <- .ClusterPrototypeScore(x, codes)
  settings <- parameters$settings
  node <- mapped$cluster
  labels <- parameters$nodes$Cluster[node]
  result <- list(cluster = labels, node = node, main = mapped$main,
    residual = x - codes[node, , drop = FALSE])
  if (parameters$probabilistic) {
    soft <- .SOMSoftProjection(x, codes, parameters$nodes,
      n_nodes = settings$soft_n_nodes %||% 3L, soft_kernel = settings$soft_kernel %||% "inverse",
      soft_bandwidth = settings$soft_bandwidth, margin_threshold = settings$boundary_margin_threshold %||% .2,
      entropy_threshold = settings$boundary_entropy_threshold %||% .6)
    result$soft <- soft
    columns <- grep("^NodeProb_[0-9]+$", names(parameters$nodes), value = TRUE)
    result$probability <- as.matrix(parameters$nodes[node, columns, drop = FALSE])
    if (identical(settings$assignment, "soft")) {
      result$cluster <- soft$cluster
      result$probability <- soft$probability
    }
  }
  result
}

.ClusterParameterScore <- function(parameters, data, observed = parameters$variables) {
  unmasked <- identical(observed, parameters$variables)
  n <- nrow(data)
  out <- list(cluster = rep(NA_integer_, n), main = rep(NA_real_, n),
    distance = rep(NA_real_, n), boundary = rep(NA, n), valid = rep(FALSE, n))
  if (!is.null(parameters$pca) || !is.null(parameters$mca)) out$reconstruction <- rep(NA_real_, n)
  if (parameters$som) {
    out$node <- rep(NA_integer_, n)
    out$residual <- matrix(NA_real_, n, length(observed), dimnames = list(NULL, observed))
  }
  if (parameters$probabilistic) {
    k <- if (parameters$som) sum(grepl("^NodeProb_[0-9]+$", names(parameters$nodes))) else
      if (!is.null(parameters$gaussian)) length(parameters$gaussian$pro) else length(parameters$lca$P)
    out$probability <- matrix(NA_real_, n, k)
  }
  if (!n) return(out)
  categorical <- !is.null(parameters$lca) || !is.null(parameters$mca) || !is.null(parameters$gower)
  if (categorical) {
    valid <- stats::complete.cases(data[, observed, drop = FALSE])
    if (!is.null(parameters$lca)) {
      scored <- .ClusterLatentScore(parameters, data, observed)
      valid <- valid & scored$valid
      x <- NULL
    } else if (!is.null(parameters$mca)) {
      mca <- parameters$mca
      indicator <- matrix(0, n, length(mca$item))
      for (v in observed) {
        columns <- which(mca$item == v)
        index <- match(as.character(data[[v]]), mca$levels[[v]])
        valid <- valid & !is.na(index)
        rows <- which(!is.na(index))
        indicator[cbind(rows, columns[index[rows]])] <- 1
      }
      profile <- indicator / length(parameters$variables)
      retained <- mca$item %in% observed
      masses <- mca$masses[retained]
      scaled <- sweep(sweep(profile[, retained, drop = FALSE], 2L, masses, "-"), 2L, sqrt(masses), "/")
      basis <- sweep(mca$weights[retained, , drop = FALSE], 1L, sqrt(masses), "*")
      # The frozen MCA score is profile %*% V. Its reconstruction basis has
      # unit-length columns in the chi-square metric used here.
      if (length(observed) == length(parameters$variables)) {
        x <- .NativeNoveltyMultiply(profile, mca$weights)
      } else x <- .ClusterLeastSquares(scaled, basis)$scores
      reconstruction <- .NativeNoveltyReconstruction(scaled, basis)
    } else x <- NULL
  } else {
    x <- .ClusterObservedMatrix(parameters, data, observed)
    valid <- rowSums(!is.finite(x)) == 0L
    if (!is.null(parameters$pca)) {
      pca <- parameters$pca
      if (isTRUE(pca$scale$center)) x <- sweep(x, 2L, pca$scale$means[observed], "-")
      if (isTRUE(pca$scale$scale)) {
        spread <- pca$scale$sds[observed]
        spread[is.na(spread) | spread == 0] <- 1
        x <- sweep(x, 2L, spread, "/")
      }
      reconstruction <- .NativeNoveltyReconstruction(x, pca$weights[observed, , drop = FALSE])
      x <- if (length(observed) == length(parameters$variables))
        .NativeNoveltyMultiply(x, pca$weights) else
        .ClusterLeastSquares(x, pca$loadings[observed, , drop = FALSE])$scores
    }
  }
  out$valid <- valid
  if (!any(valid)) return(out)
  dimensions <- match(observed, parameters$variables)
  if (parameters$som) {
    scored <- .ClusterSOMScore(parameters, x[valid, , drop = FALSE], observed)
    out$node <- rep(NA_integer_, n)
    out$node[valid] <- scored$node
    out$residual <- matrix(NA_real_, n, length(observed), dimnames = list(NULL, observed))
    out$residual[valid, ] <- scored$residual
    if (!is.null(scored$soft)) {
      out$soft <- scored$soft
      out$boundary[valid] <- scored$soft$boundary
    }
  } else if (!is.null(parameters$lca)) {
    scored$probability <- scored$probability[valid, , drop = FALSE]
    scored$main <- scored$main[valid]
    scored$cluster <- max.col(scored$probability, ties.method = if (unmasked) "random" else "first")
  } else if (!is.null(parameters$gower)) {
    distances <- .GowerToMedoids(data[valid, , drop = FALSE], parameters$medoids,
      observed, parameters$gower[observed])
    scored <- list(cluster = max.col(-distances, ties.method = if (unmasked) "random" else "first"), main = apply(distances, 1L, min))
  } else if (!is.null(parameters$gaussian)) {
    scored <- .ClusterGaussianScore(x[valid, , drop = FALSE], parameters$gaussian,
      if (!is.null(parameters$pca) || !is.null(parameters$mca)) seq_len(ncol(x)) else dimensions)
  } else if (!is.null(parameters$cores)) {
    if (!nrow(parameters$cores)) stop("HDBSCAN prediction has no usable training cores.", call. = FALSE)
    scored <- .ClusterPrototypeScore(x[valid, , drop = FALSE], parameters$cores[, dimensions, drop = FALSE])
    labels <- parameters$core_clusters[scored$cluster]
    scored$cluster <- ifelse(scored$main <= parameters$support_thresholds[as.character(labels)], labels, 0L)
  } else {
    centers <- parameters$centers %||% parameters$medoids
    scored <- .ClusterPrototypeScore(x[valid, , drop = FALSE],
      centers[, if (!is.null(parameters$pca)) seq_len(ncol(x)) else dimensions, drop = FALSE],
      parameters$distance %||% "euclidean", random_ties = unmasked && !is.null(parameters$centers))
  }
  out$cluster[valid] <- as.integer(scored$cluster)
  out$main[valid] <- scored$main
  out$distance[valid] <- scored[["distance"]] %||% scored$main
  if (!is.null(scored$probability)) {
    out$probability <- matrix(NA_real_, n, ncol(scored$probability))
    out$probability[valid, ] <- scored$probability
    if (!parameters$som) {
      sorted <- t(apply(scored$probability, 1L, sort, decreasing = TRUE))
      margin <- if (ncol(sorted) > 1L) sorted[, 1L] - sorted[, 2L] else sorted[, 1L]
      entropy <- if (ncol(sorted) > 1L) -rowSums(scored$probability * log(pmax(scored$probability,
        .Machine$double.eps))) / log(ncol(sorted)) else rep(0, nrow(sorted))
      out$boundary[valid] <- margin < (parameters$settings$boundary_margin_threshold %||% .2) |
        entropy > (parameters$settings$boundary_entropy_threshold %||% .6)
    }
  }
  if (exists("reconstruction", inherits = FALSE)) out$reconstruction[valid] <- reconstruction[valid]
  out
}
