# Synthetic cohorts are temporary. Only pooled generative parameters are kept.
.ClusterReferenceSlot <- function(model) {
  if (!is.null(model$ProjectionParameters)) return(NULL)
  if (!is.null(model$ModelInfo_SOM)) "ModelInfo_SOM" else .ClusterNativeInfo(model)
}

.ClusterGetSynthetic <- function(model) {
  model$ProjectionReference$synthetic %||% model[[.ClusterReferenceSlot(model) %||% "ProjectionReference"]]$ProjectionReference$synthetic
}

.ClusterSyntheticCovariance <- function(x) {
  p <- ncol(x)
  covariance <- matrix(stats::cov(x), p, p)
  # Sample-size-dependent ridge toward the diagonal, with a numerical floor.
  shrinkage <- min(.25, p / (nrow(x) + p))
  covariance <- (1 - shrinkage) * covariance + shrinkage * diag(diag(covariance), p)
  floor <- max(1, max(diag(covariance))) * 1e-8
  covariance + diag(max(0, floor - min(eigen(covariance, symmetric = TRUE, only.values = TRUE)$values)), p)
}

.ClusterBuildSynthetic <- function(model, min_cell_synthetic = 5L) {
  parameters <- .ClusterProjectionParameters(model)
  df_Training <- model$DataWithClusters
  vars_Used <- parameters$variables
  if (parameters$som && identical(parameters$scaling_type, "PreZScored"))
    for (j in seq_along(vars_Used)) df_Training[[vars_Used[j]]] <- df_Training[[parameters$z_variables[j]]]
  eligible <- !is.na(df_Training$Cluster) & stats::complete.cases(df_Training[, vars_Used, drop = FALSE])
  df_Training <- df_Training[eligible, , drop = FALSE]
  if (nrow(df_Training) < min_cell_synthetic) {
    warning("Fewer than five eligible training people: no safe synthetic reference can be stored.", call. = FALSE)
    return(NULL)
  }
  categorical <- if (!is.null(parameters$lca) || !is.null(parameters$mca)) vars_Used else
    if (!is.null(parameters$gower)) vars_Used[vapply(parameters$gower, function(x) x$type != "interval", logical(1))] else character()
  numeric <- setdiff(vars_Used, categorical)
  x <- if (length(numeric)) .ClusterObservedMatrix(parameters, df_Training, numeric) else matrix(0, nrow(df_Training), 0L)
  labels <- as.integer(df_Training$Cluster)
  group <- if (parameters$som) df_Training$SOM_Node else labels
  groups <- unname(split(seq_len(nrow(df_Training)), group))
  pool_nodes <- if (parameters$som) lapply(groups, function(rows) sort(unique(as.integer(group[rows])))) else NULL
  adjacency <- if (parameters$som) .SOMGridAdjacency(parameters$grid$pts) else NULL
  FindPool <- function(small) {
    candidates <- setdiff(seq_along(groups), small)
    nodes <- if (parameters$som) pool_nodes[[small]] else NULL
    if (parameters$som) {
      neighbours <- integer()
      while (!length(neighbours)) {
        frontier <- which(colSums(adjacency[nodes, , drop = FALSE]) > 0L)
        neighbours <- candidates[vapply(candidates, function(j) any(pool_nodes[[j]] %in% frontier), logical(1))]
        if (!length(neighbours)) nodes <- union(nodes, frontier)
      }
      candidates <- neighbours
    }
    own_labels <- unique(labels[groups[[small]]])
    same <- candidates[vapply(candidates, function(j) any(labels[groups[[j]]] %in% own_labels), logical(1))]
    if (length(same)) candidates <- same
    if (parameters$som) {
      points <- parameters$grid$pts
      center <- colMeans(points[nodes, , drop = FALSE])
      distance <- vapply(candidates, function(j) sum((colMeans(points[pool_nodes[[j]], , drop = FALSE]) - center)^2), numeric(1))
    } else if (length(numeric)) {
      center <- colMeans(x[groups[[small]], , drop = FALSE])
      distance <- vapply(candidates, function(j) sum((colMeans(x[groups[[j]], , drop = FALSE]) - center)^2), numeric(1))
    } else distance <- -lengths(groups)[candidates]
    list(target = candidates[which.min(distance)], nodes = nodes)
  }
  pooled <- FALSE
  # Expand through grid neighbours (including empty cells), preferring the
  # same cluster among neighbouring pools. Stored groups are disjoint.
  while (length(groups) > 1L && any(lengths(groups) < min_cell_synthetic)) {
    small <- which.min(lengths(groups))
    selected <- FindPool(small)
    target <- selected$target
    groups[[target]] <- c(groups[[target]], groups[[small]])
    if (parameters$som) {
      pool_nodes[[target]] <- union(pool_nodes[[target]], selected$nodes)
      pool_nodes <- pool_nodes[-small]
    }
    groups <- groups[-small]
    pooled <- TRUE
  }
  # A duplicate/degenerate pool mean can still equal a person's full profile.
  MatchesPerson <- function(rows) length(numeric) && any(rowSums(abs(sweep(x, 2L, colMeans(x[rows, , drop = FALSE]), "-"))) < 1e-10)
  while (length(groups) > 1L && any(vapply(groups, MatchesPerson, logical(1)))) {
    small <- which(vapply(groups, MatchesPerson, logical(1)))[1L]
    selected <- FindPool(small)
    target <- selected$target
    groups[[target]] <- c(groups[[target]], groups[[small]])
    if (parameters$som) {
      pool_nodes[[target]] <- union(pool_nodes[[target]], selected$nodes)
      pool_nodes <- pool_nodes[-small]
    }
    groups <- groups[-small]
    pooled <- TRUE
  }
  if (any(vapply(groups, MatchesPerson, logical(1)))) {
    warning("Degenerate training profiles cannot produce a synthetic mean distinct from every person; synthetic reference omitted.", call. = FALSE)
    return(NULL)
  }
  if (pooled) warning("Synthetic reference pooled sparse or individual-matching units to at least five people; rare-cluster calibration is approximate.", call. = FALSE)
  levels <- lapply(df_Training[, categorical, drop = FALSE], function(v) if (is.factor(v)) levels(v) else sort(unique(as.character(v))))
  units <- lapply(seq_along(groups), function(j) {
    rows <- groups[[j]]
    frequencies <- lapply(categorical, function(v) {
      if (!is.null(parameters$lca) && length(unique(labels[rows])) == 1L)
        return(as.numeric(parameters$lca$probs[[v]][unique(labels[rows]), ]))
      as.numeric(prop.table(table(factor(as.character(df_Training[[v]][rows]), levels = levels[[v]]))))
    })
    names(frequencies) <- categorical
    list(n = as.integer(length(rows)), weight = length(rows) / nrow(df_Training),
      cluster_weights = prop.table(table(labels[rows])),
      nodes = if (parameters$som) sort(pool_nodes[[j]]) else NULL,
      mean = if (length(numeric)) colMeans(x[rows, , drop = FALSE]) else NULL,
      covariance = if (length(numeric)) .ClusterSyntheticCovariance(x[rows, , drop = FALSE]) else NULL,
      probabilities = frequencies)
  })
  list(version = 1L, n = as.integer(nrow(df_Training)), training_n = as.integer(nrow(model$DataWithClusters)), min_cell_synthetic = as.integer(min_cell_synthetic),
    variables = vars_Used, numeric = numeric, categorical = categorical, levels = levels,
    categorical_type = vapply(df_Training[, categorical, drop = FALSE], function(v)
      if (is.ordered(v)) "ordered" else if (is.factor(v)) "factor" else if (is.numeric(v)) "numeric" else if (is.logical(v)) "logical" else "character", character(1)),
    units = units, cluster_proportions = prop.table(table(labels)),
    node_proportions = if (parameters$som) stats::setNames(lengths(groups) / nrow(df_Training), seq_along(groups)) else NULL,
    node_proportion_unit = if (parameters$som) "Pooled node group" else NULL,
    noise_proportion = mean(labels == 0L),
    overall = if (length(numeric)) list(n = as.integer(nrow(x)), mean = colMeans(x), covariance = .ClusterSyntheticCovariance(x)) else NULL,
    assumptions = if (!is.null(parameters$gower)) "Independent variables conditional on cluster; numeric covariance retained for diagnostics only." else
      if (length(categorical)) "Independent item categories conditional on generating class." else
        "Gaussian on the training-scaled input variables within cluster or pooled SOM node; HDBSCAN noise uses overall training moments.")
}

.ClusterAttachSynthetic <- function(model) {
  if (!is.null(.ClusterGetSynthetic(model))) return(model)
  seed <- as.integer((as.double(model$Specification$seed %||% 23492L) + 17011) %% .Machine$integer.max)
  model$Specification$seeds$seed_synthetic <- seed
  synthetic <- .ClusterBuildSynthetic(model)
  slot <- .ClusterReferenceSlot(model)
  if (is.null(slot)) model$ProjectionReference$synthetic <- synthetic else model[[slot]]$ProjectionReference$synthetic <- synthetic
  model
}

.SimulateReference <- function(model, n = NULL, seed = NULL) {
  synthetic <- .ClusterGetSynthetic(model)
  if (is.null(synthetic)) stop("Synthetic reference unavailable; re-export a full model with at least five eligible training people.", call. = FALSE)
  parameters <- .ClusterProjectionParameters(model)
  n <- n %||% max(2000L, 5L * (synthetic$training_n %||% synthetic$n))
  if (length(n) != 1L || !is.numeric(n) || !is.finite(n) || n < 1 || n != floor(n)) stop("n must be a positive integer.", call. = FALSE)
  seed <- seed %||% parameters$seeds$seed_synthetic %||% model$Specification$seeds$seed_synthetic %||% 40503L
  .WithClusterSeed(seed, {
    membership <- sample.int(length(synthetic$units), n, replace = TRUE, prob = vapply(synthetic$units, `[[`, numeric(1), "weight"))
    df_Data <- as.data.frame(matrix(NA_real_, n, length(synthetic$variables)))
    names(df_Data) <- synthetic$variables
    generating <- integer(n)
    for (j in seq_along(synthetic$units)) {
      rows <- which(membership == j)
      if (!length(rows)) next
      unit <- synthetic$units[[j]]
      generating[rows] <- as.integer(names(unit$cluster_weights))[sample.int(length(unit$cluster_weights), length(rows), replace = TRUE, prob = as.numeric(unit$cluster_weights))]
      if (length(synthetic$numeric)) {
        covariance <- unit$covariance
        if (!is.null(parameters$gower)) covariance <- diag(diag(covariance), ncol(covariance))
        z <- sweep(matrix(stats::rnorm(length(rows) * length(synthetic$numeric)), length(rows)) %*% chol(covariance), 2L, unit$mean, "+")
        noise <- which(generating[rows] == 0L)
        if (!is.null(parameters$cores) && length(noise)) z[noise, ] <- sweep(
          matrix(stats::rnorm(length(noise) * ncol(z)), length(noise)) %*% chol(synthetic$overall$covariance), 2L, synthetic$overall$mean, "+")
        # Invert training scaling only to feed the ordinary frozen projector.
        if (!is.null(parameters$scaling) && !parameters$scaling_type %in% c("None", "PreZScored")) {
          table <- parameters$scaling$Parameters
          index <- match(synthetic$numeric, table$Variable)
          if (isTRUE(parameters$scaling$Scale)) z <- sweep(z, 2L, table$SD[index], "*")
          if (isTRUE(parameters$scaling$Center)) z <- sweep(z, 2L, table$Mean[index], "+")
        }
        df_Data[rows, synthetic$numeric] <- z
      }
      for (v in synthetic$categorical) df_Data[rows, v] <- sample(synthetic$levels[[v]], length(rows), replace = TRUE, prob = unit$probabilities[[v]])
    }
    for (v in synthetic$categorical) {
      type <- synthetic$categorical_type[[v]]
      if (type %in% c("factor", "ordered")) df_Data[[v]] <- factor(df_Data[[v]], levels = synthetic$levels[[v]], ordered = type == "ordered")
      if (type == "numeric") df_Data[[v]] <- as.numeric(df_Data[[v]])
      if (type == "logical") df_Data[[v]] <- as.logical(df_Data[[v]])
    }
    if (parameters$som && identical(parameters$scaling_type, "PreZScored"))
      for (j in seq_along(parameters$variables)) df_Data[[parameters$z_variables[j]]] <- df_Data[[parameters$variables[j]]]
    list(data = df_Data, cluster = generating)
  })
}

.ClusterSyntheticCalibration <- function(model, mask, reference_quantiles = 1000L) {
  parameters <- .ClusterProjectionParameters(model)
  observed <- setdiff(parameters$variables, mask)
  cohort <- .SimulateReference(model)
  full <- .WithClusterSeed(parameters$seeds$seed_synthetic %||% 40503L, .ClusterParameterScore(parameters, cohort$data))
  # HDBSCAN mask support is calibrated from synthetic nearest-core distances;
  # synthetic rows must never be identified by exact equality with training cores.
  if (!is.null(parameters$cores)) {
    x <- .ClusterObservedMatrix(parameters, cohort$data, observed)
    distances <- .ClusterPrototypeScore(x, parameters$cores[, match(observed, parameters$variables), drop = FALSE])
    full_x <- .ClusterObservedMatrix(parameters, cohort$data, parameters$variables)
    full_distances <- .ClusterPrototypeScore(full_x, parameters$cores)
    for (k in names(parameters$support_thresholds)) {
      own <- full$cluster == as.integer(k)
      if (!any(own)) next
      denominator <- stats::quantile(full_distances$main[own], .95, na.rm = TRUE)
      numerator <- stats::quantile(distances$main[own], .95, na.rm = TRUE)
      if (is.finite(denominator) && denominator > 0)
        parameters$support_thresholds[k] <- parameters$support_thresholds[k] * numerator / denominator
    }
  }
  if (parameters$som && identical(parameters$settings$soft_kernel, "gaussian") &&
      identical(parameters$settings$bandwidth_source, "auto")) {
    preliminary <- .ClusterParameterScore(parameters, cohort$data, observed)
    bandwidth <- stats::median(preliminary$main[is.finite(preliminary$main)])
    parameters$settings$soft_bandwidth <- if (is.finite(bandwidth) && bandwidth > 0) bandwidth else 1
  }
  scored <- .WithClusterSeed(parameters$seeds$seed_synthetic %||% 40503L, .ClusterParameterScore(parameters, cohort$data, observed))
  moments <- .ClusterMaskedMoments(scored)
  distance <- .ClusterMaskedScores(scored, moments)
  transport <- NULL
  if (!is.null(parameters$lca) || !is.null(parameters$mca)) {
    # Fitted categorical distributions can assign zero mass to responses absent
    # from a class. Anchor their optimistic synthetic tails to the already
    # exported full-variable held-out quantiles, without retaining or refitting
    # any people. This is a conservative approximation, not conformal coverage.
    anchor <- model$ProjectionReference %||% .ClusterBaseReference(model)
    full_score <- .ClusterMaskedScores(full, anchor$moments)
    probabilities <- (rank(distance, ties.method = "max") - .5) / length(distance)
    full_quantiles <- stats::quantile(full_score, probabilities, type = 1L, names = FALSE, na.rm = TRUE)
    held_quantiles <- stats::approx(anchor$reference$probabilities, anchor$reference$values,
      xout = probabilities, rule = 2L)$y
    adjustment <- length(observed) / length(parameters$variables) * pmax(0, held_quantiles - full_quantiles)
    distance <- distance + adjustment
    transport <- list(policy = "Conservative categorical tail transport from full-variable held-out aggregate quantiles; adjustment scaled by observed variable proportion.",
      observed_share = length(observed) / length(parameters$variables), max_adjustment = max(adjustment))
  }
  check <- .ClusterRecovery(full$cluster, scored$cluster, scored$boundary, full$boundary, mask, parameters$labels)
  check$calibration_source <- "synthetic"
  baseline <- .ClusterRecovery(cohort$cluster, full$cluster, full$boundary, full$boundary, character(), parameters$labels)
  check$synthetic_baseline <- baseline$overall$MeanARI
  residual <- if (!is.null(scored$residual)) lapply(seq_along(observed), function(i) .ClusterQuantileReference(scored$residual[, i]^2, reference_quantiles)) else NULL
  names(residual) <- if (!is.null(residual)) observed else NULL
  structure <- if (parameters$som && parameters$probabilistic && length(observed) >= 2L) {
    x <- .ClusterObservedMatrix(parameters, cohort$data, observed)
    .StructureReference(x, scored$cluster, model$StructureReference$control %||% model$ModelInfo_SOM$ProjectionReference$structure$control %||% list())
  } else NULL
  list(mask = sort(mask, method = "radix"), observed = observed, parameters = parameters, moments = moments,
    source_signature = digest::digest(.ClusterProjectionParameters(model), algo = "xxhash64"),
    reference = .ClusterQuantileReference(distance, reference_quantiles), residual_reference = residual,
    mask_check = check, calibration_source = "synthetic", scoring_version = 2L, structure = structure,
    categorical_tail_transport = transport,
    group_reference = if (parameters$som) .ClusterGroupReference(distance, scored$node, parameters) else NULL,
    cluster_profiles = if (parameters$som) lapply(sort(unique(scored$cluster)), function(k)
      colMeans(.ClusterObservedMatrix(parameters, cohort$data[scored$cluster == k, , drop = FALSE], observed))) else NULL,
    cluster_proportions = prop.table(table(scored$cluster)),
    node_proportions = if (parameters$som) prop.table(table(scored$node)) else NULL)
}

.ClusterResolveCalibration <- function(model, mask, reference_quantiles = 1000L) {
  key <- .ClusterMaskKey(mask)
  cached <- model$MaskedProjectionCache[[key]]
  signature <- digest::digest(.ClusterProjectionParameters(model), algo = "xxhash64")
  if (!is.null(cached) && identical(cached$source_signature, signature)) return(cached)
  if (!is.null(model$DataWithClusters) && is.null(model$ProjectionParameters)) {
    cached <- .WithClusterSeed(model$Specification$seed %||% 23492L, .ClusterMaskedReference(model, mask, reference_quantiles = reference_quantiles))
    if (is.null(cached$calibration_source)) cached$calibration_source <- "training_rows"
  } else cached <- .ClusterSyntheticCalibration(model, mask, reference_quantiles)
  cached$mask_check$calibration_source <- cached$calibration_source
  cached
}
