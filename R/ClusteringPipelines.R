.AddClusterRowID <- function(data, data_name = "data") {
  if (!is.data.frame(data)) stop(data_name, " must be a data frame.")
  if (".row_id" %in% names(data)) {
    if (anyNA(data$.row_id) || anyDuplicated(data$.row_id)) {
      stop(data_name, "$.row_id must be nonmissing and unique for merge-safe clustering outputs.")
    }
  } else {
    data$.row_id <- seq_len(nrow(data))
  }
  attr(data$.row_id, "label") <- "Row ID"
  data
}

#' Prepare numeric variables and retain the scaling parameters for projection.
#' @noRd
.PrepareClusterNumeric <- function(data, variables, Scaling) {
  if (!is.data.frame(data)) stop("data must be a data frame.")
  if (is.null(variables)) variables <- names(data)[vapply(data, is.numeric, logical(1))]
  if (!is.character(variables) || !length(variables)) stop("variables must be a non-empty character vector.")
  if (length(setdiff(variables, names(data)))) stop("data is missing required clustering variables.")
  if (!all(vapply(data[variables], is.numeric, logical(1)))) stop("All clustering variables must be numeric.")
  df_scidr <- .AddClusterRowID(data)
  if (Scaling == "None" || Scaling == "PreZScored") {
    X <- as.matrix(df_scidr[variables])
    z_obj <- NULL
  } else {
    z_obj <- ZScore_CreateObject(
      data = df_scidr, variables = variables, names_prefix = ".scidr_z_",
      RetainLabels = FALSE,
      center = Scaling %in% c("Center and Scale", "Center Only"),
      scale = Scaling %in% c("Center and Scale", "Scale Only")
    )
    X <- as.matrix(z_obj$ZScores)
    colnames(X) <- variables
  }
  list(data = df_scidr, X = X, complete_rows = stats::complete.cases(X),
       variables = variables, Scaling = Scaling, ZScoreObject = z_obj)
}

.ResolveNumericClusterScaling <- function(ZScoreType = NULL, Scaling = NULL) {
  choices <- c("Center and Scale", "Center Only", "Scale Only", "None", "PreZScored")
  if (is.null(ZScoreType) && is.null(Scaling)) return(choices[[1]])
  if (!is.null(ZScoreType) && (!is.character(ZScoreType) || length(ZScoreType) != 1L ||
      !ZScoreType %in% choices)) {
    stop("ZScoreType must be one of: ", paste(choices, collapse = ", "), ".")
  }
  if (!is.null(Scaling) && (!is.character(Scaling) || length(Scaling) != 1L ||
      !Scaling %in% choices)) {
    stop("Scaling must be one of: ", paste(choices, collapse = ", "), ".")
  }
  if (!is.null(ZScoreType) && !is.null(Scaling) && !identical(ZScoreType, Scaling)) {
    stop("ZScoreType and Scaling specify different preprocessing; supply only one or use matching values.")
  }
  if (is.null(ZScoreType)) Scaling else ZScoreType
}

.MclustModelNames <- c(`1` = "EEI", `2` = "VVI", `3` = "EEE", `6` = "VVV")
.MclustModelLabels <- c(
  `1` = "Model 1: equal variance, zero covariance",
  `2` = "Model 2: varying variance, zero covariance",
  `3` = "Model 3: equal variance, equal covariance",
  `6` = "Model 6: varying variance, varying covariance"
)

.SOMMclustParameterCount <- function(model, p, k) {
  model <- .ResolveMclustModels(model, "model")
  if (length(model) != 1L || !is.numeric(p) || length(p) != 1L ||
      !is.finite(p) || p < 1L || !is.numeric(k) || length(k) != 1L ||
      !is.finite(k) || k < 1L) {
    stop("model, p, and k must each identify one valid mixture specification.",
      call. = FALSE)
  }
  if (!requireNamespace("mclust", quietly = TRUE)) {
    stop("Package 'mclust' is required to count SOM mixture parameters.",
      call. = FALSE)
  }
  as.integer(mclust::nMclustParams(.MclustModelNames[[as.character(model)]],
    d = as.integer(p), G = as.integer(k)))
}

.ResolveMclustModels <- function(models, argument = "models") {
  if (is.character(models)) {
    models <- match(toupper(models), unname(.MclustModelNames)) %>%
      {as.integer(names(.MclustModelNames))[.]}
  }
  if (!is.numeric(models) || !length(models) || anyNA(models) ||
      any(models != as.integer(models)) ||
      any(!as.integer(models) %in% as.integer(names(.MclustModelNames)))) {
    stop(
      argument, " must contain Mclust names EEI, VVI, EEE, VVV or IDs 1, 2, 3, 6. ",
      "Models 4 and 5 require OpenMx and are intentionally unsupported."
    )
  }
  as.integer(models)
}

# tidyLPA's mclust backend runs a bootstrap likelihood-ratio test (for every
# k up to the one fitted) and MclustBootstrap for each fit, 100 resamples each
# by default. nboot sets both; 0 skips the resampling, which is most of the
# cost, and its BLRT results are then not meaningful.
.FitTidyLPAMclust <- function(X, k, model, control = NULL, nboot = 100L) {
  model <- .ResolveMclustModels(model, "model")
  args <- list(
    df = as.data.frame(X),
    n_profiles = as.integer(k),
    models = model,
    package = "mclust",
    nboot = as.integer(nboot)
  )
  if (!is.null(control)) args$control <- control
  result <- suppressMessages(do.call(tidyLPA::estimate_profiles, args))
  # tidyLPA counts off-diagonal covariances twice for EEE/VVV. Repair the
  # reported penalties using the already fitted mclust model, never a refit.
  for (i in seq_along(result)) {
    profile <- result[[i]]
    count <- profile$model$df
    fit <- profile$fit
    if (is.null(count) || is.null(fit[["parameters"]]) || is.null(fit[["n"]])) next
    delta <- count - fit[["parameters"]]
    n <- fit[["n"]]
    if (is.finite(delta) && delta != 0 && is.finite(n) && n > 0) {
      penalties <- c(AIC = 2, AWE = 2 * (1.5 + log(n)), BIC = log(n),
        CAIC = log(n) + 1, KIC = 3, SABIC = log((n + 2) / 24), ICL = -log(n))
      for (metric in intersect(names(penalties), names(fit)))
        fit[[metric]] <- fit[[metric]] + delta * penalties[[metric]]
    }
    fit[["parameters"]] <- as.integer(count)
    fit[["ICL"]] <- -fit[["ICL"]]
    fit[["LogLik"]] <- profile$model$loglik
    result[[i]]$fit <- fit
  }
  result
}

.WeightedLogDensity <- function(X, mean, covariance, diagonal = FALSE) {
  X <- as.matrix(X)
  p <- ncol(X)
  if (diagonal) {
    variance <- pmax(as.numeric(covariance), .Machine$double.eps)
    centered <- sweep(X, 2, mean, "-")
    return(-0.5 * (p * log(2 * pi) + sum(log(variance)) +
      rowSums(sweep(centered^2, 2, variance, "/"))))
  }
  covariance <- (covariance + t(covariance)) / 2
  chol_covariance <- chol(covariance)
  centered <- sweep(X, 2, mean, "-")
  solved <- backsolve(chol_covariance, t(centered), transpose = TRUE)
  -0.5 * (p * log(2 * pi) + 2 * sum(log(diag(chol_covariance))) +
    colSums(solved^2))
}

.WeightedSOMPosterior <- function(object, newdata) {
  X <- as.matrix(newdata)
  log_density <- vapply(seq_len(object$k), function(cluster) {
    .WeightedLogDensity(X, object$means[cluster, ], object$covariances[[cluster]],
      diagonal = object$diagonal) + log(object$proportions[[cluster]])
  }, numeric(nrow(X)))
  if (is.null(dim(log_density))) log_density <- matrix(log_density, ncol = 1L)
  maximum <- apply(log_density, 1, max)
  posterior <- exp(log_density - maximum)
  posterior <- posterior / rowSums(posterior)
  list(classification = max.col(posterior), z = posterior)
}

# Multiple starts use an isolated stream; failed starts cannot hide a valid fit.
.FitWeightedSOMMclust <- function(X, weights, k, model,
    itmax = 1000L, tol = 1e-05, starts = 10L, seed = 23492L) {
  if (!is.numeric(starts) || length(starts) != 1L || !is.finite(starts) ||
      starts < 1L || starts != floor(starts)) stop("mixture_weighted_starts must be a positive integer.")
  .ClusterSeeds(seed)
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv()) else
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  }, add = TRUE)
  best <- NULL
  for (start in seq_len(starts)) {
    set.seed(as.integer((as.double(seed) + start - 1) %% .Machine$integer.max))
    fit <- tryCatch(.FitWeightedSOMMclustStart(X, weights, k, model, itmax, tol),
      error = function(e) e)
    if (!inherits(fit, "error") && (is.null(best) || fit$loglik > best$loglik)) best <- fit
  }
  if (is.null(best)) stop("All weighted mixture starts failed: ", conditionMessage(fit))
  best
}

.FitWeightedSOMMclustStart <- function(X, weights, k, model,
    itmax = 1000L, tol = 1e-05) {
  model <- .ResolveMclustModels(model, "model")
  if (!model %in% c(1L, 2L, 3L)) {
    stop("Occupancy-weighted SOM mixtures support Models 1, 2, and 3; Model ",
      model, " is not supported.")
  }
  X <- as.matrix(X)
  weights <- as.numeric(weights)
  if (nrow(X) < k || any(!is.finite(X)) || any(!is.finite(weights)) ||
      any(weights <= 0)) {
    stop("Weighted SOM mixture requires finite node prototypes and positive node weights.")
  }
  p <- ncol(X)
  total_weight <- sum(weights)
  initial <- stats::kmeans(X, centers = k, nstart = 1L)$cluster
  z <- matrix(0, nrow(X), k)
  z[cbind(seq_len(nrow(X)), initial)] <- 1
  covariance_floor <- max(1e-08, mean(apply(X, 2, stats::var, na.rm = TRUE)) * 1e-08)
  log_likelihood <- -Inf
  converged <- FALSE
  for (iteration in seq_len(as.integer(itmax))) {
    effective <- z * weights
    nk <- colSums(effective)
    if (any(nk <= 0)) stop("A weighted SOM mixture component became empty.")
    proportions <- nk / total_weight
    means <- sweep(crossprod(effective, X), 1, nk, "/")
    diagonal <- model %in% c(1L, 2L)
    covariances <- vector("list", k)
    if (model == 1L) {
      variance <- rep(0, p)
      for (cluster in seq_len(k)) {
        centered <- sweep(X, 2, means[cluster, ], "-")
        variance <- variance + colSums(effective[, cluster] * centered^2)
      }
      variance <- pmax(variance / total_weight, covariance_floor)
      covariances <- rep(list(variance), k)
    } else if (model == 2L) {
      for (cluster in seq_len(k)) {
        centered <- sweep(X, 2, means[cluster, ], "-")
        covariances[[cluster]] <- pmax(
          colSums(effective[, cluster] * centered^2) / nk[[cluster]], covariance_floor)
      }
    } else {
      covariance <- matrix(0, p, p)
      for (cluster in seq_len(k)) {
        centered <- sweep(X, 2, means[cluster, ], "-")
        covariance <- covariance + crossprod(centered * effective[, cluster], centered)
      }
      covariance <- covariance / total_weight
      diag(covariance) <- diag(covariance) + covariance_floor
      covariances <- rep(list(covariance), k)
    }
    object <- list(k = k, means = means, covariances = covariances,
      proportions = proportions, diagonal = diagonal)
    posterior <- .WeightedSOMPosterior(object, X)$z
    mixture_density <- rowSums(vapply(seq_len(k), function(cluster) {
      exp(.WeightedLogDensity(X, means[cluster, ], covariances[[cluster]], diagonal) +
        log(proportions[[cluster]]))
    }, numeric(nrow(X))))
    updated_log_likelihood <- sum(weights * log(pmax(mixture_density, .Machine$double.xmin)))
    if (is.finite(log_likelihood) &&
        abs(updated_log_likelihood - log_likelihood) <= tol * (1 + abs(log_likelihood))) {
      z <- posterior
      log_likelihood <- updated_log_likelihood
      converged <- TRUE
      break
    }
    z <- posterior
    log_likelihood <- updated_log_likelihood
  }
  effective_parameters <- if (model == 1L) {
    (k - 1L) + k * p + p
  } else if (model == 2L) {
    (k - 1L) + k * p + k * p
  } else {
    (k - 1L) + k * p + p * (p + 1) / 2
  }
  entropy <- 1 - (-sum(weights * z * log(pmax(z, .Machine$double.xmin))) /
    (total_weight * log(k)))
  out <- c(object, list(
    classification = max.col(z), z = z, loglik = log_likelihood,
    weights = weights, model = model, converged = converged,
    iterations = iteration,
    fit_info = dplyr::tibble(
      AIC = -2 * log_likelihood + 2 * effective_parameters,
      BIC = -2 * log_likelihood + log(total_weight) * effective_parameters,
      ICL = -2 * log_likelihood + log(total_weight) * effective_parameters -
        2 * sum(weights * log(pmax(apply(z, 1, max), .Machine$double.eps))),
      LogLik = log_likelihood,
      Entropy = entropy, BLRTStatistic = NA_real_, BLRTPValue = NA_real_,
      WeightedLogLikelihood = log_likelihood,
      EffectiveSampleSize = total_weight,
      WeightedParameterCount = effective_parameters,
      WeightedConverged = converged, WeightedIterations = iteration)))
  class(out) <- "WeightedSOMMclust"
  out
}

.ProjectClusterNumeric <- function(object, data) {
  vars <- object$vars_used
  if (!is.data.frame(data)) stop("data must be a data frame.")
  if (length(setdiff(vars, names(data)))) {
    stop("data is missing required clustering variable(s): ", paste(setdiff(vars, names(data)), collapse = ", "))
  }
  data <- .ApplyOrdinalMaps(data, object$Specification$OrdinalScores)
  df_scidr <- .AddClusterRowID(data, "data")
  Scaling <- object$Specification$preprocessing$Scaling
  if (Scaling == "None" || Scaling == "PreZScored") {
    X <- as.matrix(df_scidr[vars])
  } else {
    z <- ZScore_Project(data = df_scidr, variables = vars,
                       parameters = object$Specification$preprocessing$ZScoreObject,
                       ParameterInputType = "ZScoreObj", names_prefix = ".scidr_z_")
    X <- as.matrix(z$ZScores)
    colnames(X) <- vars
  }
  list(data = df_scidr, X = X, complete_rows = stats::complete.cases(X),
       variables = vars)
}

.ClusterJaccard <- function(reference, resampled, noise_label = NULL) {
  clusters <- sort(unique(reference[!is.na(reference)]))
  if (!is.null(noise_label)) clusters <- setdiff(clusters, noise_label)
  dplyr::bind_rows(lapply(clusters, function(this_cluster) {
    a <- reference == this_cluster
    candidates <- unique(resampled[!is.na(resampled)])
    if (!is.null(noise_label)) candidates <- setdiff(candidates, noise_label)
    j <- vapply(candidates, function(candidate) {
      b <- resampled == candidate
      sum(a & b, na.rm = TRUE) / sum(a | b, na.rm = TRUE)
    }, numeric(1))
    dplyr::tibble(Cluster = this_cluster, Jaccard = if (length(j)) max(j) else NA_real_)
  }))
}

.ClusterPartitionMetrics <- function(reference, resampled) {
  keep <- !is.na(reference) & !is.na(resampled)
  reference <- reference[keep]
  resampled <- resampled[keep]
  if (length(reference) < 2L) {
    return(c(VI = NA_real_, NMI = NA_real_, FowlkesMallows = NA_real_))
  }
  tab <- table(reference, resampled)
  n <- sum(tab)
  pij <- tab / n
  pi <- rowSums(pij)
  pj <- colSums(pij)
  nonzero <- pij > 0
  mutual_information <- sum(pij[nonzero] * log(
    pij[nonzero] / (pi[row(pij)[nonzero]] * pj[col(pij)[nonzero]])))
  entropy_reference <- -sum(pi[pi > 0] * log(pi[pi > 0]))
  entropy_resampled <- -sum(pj[pj > 0] * log(pj[pj > 0]))
  vi <- entropy_reference + entropy_resampled - 2 * mutual_information
  nmi <- if ((entropy_reference + entropy_resampled) > 0) {
    2 * mutual_information / (entropy_reference + entropy_resampled)
  } else 1
  pair_counts <- tab * (tab - 1) / 2
  true_pairs <- sum(rowSums(tab) * (rowSums(tab) - 1) / 2)
  predicted_pairs <- sum(colSums(tab) * (colSums(tab) - 1) / 2)
  shared_pairs <- sum(pair_counts)
  precision <- if (predicted_pairs > 0) shared_pairs / predicted_pairs else NA_real_
  recall <- if (true_pairs > 0) shared_pairs / true_pairs else NA_real_
  fm <- if (is.finite(precision) && is.finite(recall)) sqrt(precision * recall) else NA_real_
  c(VI = vi, NMI = nmi, FowlkesMallows = fm)
}

.ValidateStabilityFractions <- function(stability_fractions) {
  if (!is.numeric(stability_fractions) || !length(stability_fractions) ||
      any(!is.finite(stability_fractions)) || any(stability_fractions <= 0) ||
      any(stability_fractions >= 1) || anyDuplicated(stability_fractions)) {
    stop("stability_fractions must contain unique finite fractions strictly between 0 and 1.", call. = FALSE)
  }
  sort(as.numeric(stability_fractions), decreasing = TRUE)
}

.ClusterCoMembershipSummary <- function(reference, resampled) {
  keep <- !is.na(reference) & !is.na(resampled)
  reference <- reference[keep]
  resampled <- resampled[keep]
  if (!length(reference)) {
    return(list(by_cluster = dplyr::tibble(), between_clusters = dplyr::tibble()))
  }
  contingency <- table(reference, resampled)
  reference_clusters <- as.integer(rownames(contingency))
  refit_clusters <- as.integer(colnames(contingency))
  reference_n <- rowSums(contingency)
  refit_n <- colSums(contingency)
  n_total <- sum(contingency)
  by_cluster <- dplyr::bind_rows(lapply(seq_along(reference_clusters), function(i) {
    counts <- as.numeric(contingency[i, ])
    within_denominator <- choose(reference_n[[i]], 2)
    cohesion <- if (within_denominator > 0) {
      sum(choose(counts, 2)) / within_denominator
    } else NA_real_
    cross_denominator <- reference_n[[i]] * (n_total - reference_n[[i]])
    cross_mixing <- if (cross_denominator > 0) {
      sum(counts * (refit_n - counts)) / cross_denominator
    } else NA_real_
    dplyr::tibble(ReferenceCluster = reference_clusters[[i]],
      ReferenceParticipants = reference_n[[i]], Cohesion = cohesion,
      CrossMixing = cross_mixing)
  }))
  pairs <- utils::combn(seq_along(reference_clusters), 2L, simplify = FALSE)
  between_clusters <- dplyr::bind_rows(lapply(pairs, function(pair) {
    i <- pair[[1]]
    j <- pair[[2]]
    probability <- sum(contingency[i, ] * contingency[j, ]) /
      (reference_n[[i]] * reference_n[[j]])
    dplyr::tibble(ReferenceCluster1 = reference_clusters[[i]],
      ReferenceCluster2 = reference_clusters[[j]],
      CoassignmentProbability = probability)
  }))
  list(by_cluster = by_cluster, between_clusters = between_clusters)
}

.ClusterSplitMergeDiagnostics <- function(reference, resampled) {
  keep <- !is.na(reference) & !is.na(resampled)
  reference <- reference[keep]
  resampled <- resampled[keep]
  if (!length(reference)) {
    return(list(reference = dplyr::tibble(), refit = dplyr::tibble()))
  }
  contingency <- table(reference, resampled)
  reference_clusters <- as.integer(rownames(contingency))
  refit_clusters <- as.integer(colnames(contingency))
  reference_n <- rowSums(contingency)
  refit_n <- colSums(contingency)
  EffectiveGroups <- function(counts) {
    probabilities <- counts[counts > 0] / sum(counts)
    exp(-sum(probabilities * log(probabilities)))
  }
  reference_table <- dplyr::bind_rows(lapply(seq_along(reference_clusters), function(i) {
    counts <- as.numeric(contingency[i, ])
    best <- which.max(counts)
    union <- reference_n[[i]] + refit_n[[best]] - counts[[best]]
    dplyr::tibble(ReferenceCluster = reference_clusters[[i]],
      DominantRefitCluster = refit_clusters[[best]],
      DominantRefitShare = counts[[best]] / reference_n[[i]],
      EffectiveRefitClusters = EffectiveGroups(counts),
      BestJaccard = if (union > 0) counts[[best]] / union else NA_real_)
  }))
  refit_table <- dplyr::bind_rows(lapply(seq_along(refit_clusters), function(j) {
    counts <- as.numeric(contingency[, j])
    dominant <- which.max(counts)
    dplyr::tibble(RefitCluster = refit_clusters[[j]],
      DominantReferenceCluster = reference_clusters[[dominant]],
      DominantReferenceShare = counts[[dominant]] / refit_n[[j]],
      EffectiveReferenceClusters = EffectiveGroups(counts))
  }))
  list(reference = reference_table, refit = refit_table)
}

.ClusterProfileRecovery <- function(reference, resampled, profile_data) {
  keep <- !is.na(reference) & !is.na(resampled) & stats::complete.cases(profile_data)
  reference <- reference[keep]
  resampled <- resampled[keep]
  profile_data <- as.matrix(profile_data[keep, , drop = FALSE])
  if (!length(reference) || !nrow(profile_data)) return(dplyr::tibble())
  split_merge <- .ClusterSplitMergeDiagnostics(reference, resampled)$reference
  dplyr::bind_rows(lapply(seq_len(nrow(split_merge)), function(i) {
    reference_cluster <- split_merge$ReferenceCluster[[i]]
    refit_cluster <- split_merge$DominantRefitCluster[[i]]
    reference_profile <- colMeans(profile_data[reference == reference_cluster, , drop = FALSE])
    refit_profile <- colMeans(profile_data[resampled == refit_cluster, , drop = FALSE])
    correlation <- if (length(reference_profile) > 1L &&
        stats::sd(reference_profile) > 0 && stats::sd(refit_profile) > 0) {
      stats::cor(reference_profile, refit_profile)
    } else NA_real_
    dplyr::tibble(ReferenceCluster = reference_cluster,
      MatchedRefitCluster = refit_cluster, ProfileCorrelation = correlation,
      ProfileRMSE = sqrt(mean((reference_profile - refit_profile)^2)))
  }))
}

.ClusterMatchedAssignments <- function(reference, resampled, noise_label = NULL) {
  clusters <- sort(unique(reference[!is.na(reference)]))
  if (!is.null(noise_label)) clusters <- setdiff(clusters, noise_label)
  out <- rep(NA_integer_, length(reference))
  for (cluster in clusters) {
    candidates <- unique(resampled[!is.na(resampled)])
    if (!is.null(noise_label)) candidates <- setdiff(candidates, noise_label)
    if (!length(candidates)) next
    scores <- vapply(candidates, function(candidate) {
      a <- reference == cluster
      b <- resampled == candidate
      sum(a & b, na.rm = TRUE) / sum(a | b, na.rm = TRUE)
    }, numeric(1))
    out[reference == cluster] <- candidates[[which.max(scores)]]
  }
  out
}

.ClusterStabilityDiagnostics <- function(reference, assignments, valid_reference,
    row_id = seq_along(reference), noise_label = NULL, coassignment_limit = 2000L) {
  LabelRowID <- function(x) {
    attr(x, "label") <- "Row ID"
    x
  }
  successful <- Filter(Negate(is.null), assignments)
  n_success <- length(successful)
  empty <- list(
    participant_inclusion = dplyr::tibble(), cluster_inclusion = dplyr::tibble(),
    coassignment = list(status = "not_available", reason = "No successful refits.",
      matrix = NULL, .row_id = LabelRowID(row_id[integer()])))
  if (!n_success || !length(valid_reference)) return(empty)
  reference_complete <- reference[valid_reference]
  clusters <- sort(unique(reference_complete[!is.na(reference_complete)]))
  if (!is.null(noise_label)) clusters <- setdiff(clusters, noise_label)
  inclusion_count <- integer(length(valid_reference))
  inclusion_denominator <- integer(length(valid_reference))
  for (result in successful) {
    result_complete <- result[valid_reference]
    matched <- .ClusterMatchedAssignments(reference_complete, result_complete, noise_label)
    eligible <- !is.na(matched) & !is.na(result_complete)
    inclusion_denominator[eligible] <- inclusion_denominator[eligible] + 1L
    inclusion_count[eligible] <- inclusion_count[eligible] +
      as.integer(result_complete[eligible] == matched[eligible])
  }
  participant_inclusion <- dplyr::tibble(
    .row_id = row_id[valid_reference],
    Cluster = reference_complete,
    SuccessfulRefits = inclusion_denominator,
    InclusionProbability = ifelse(inclusion_denominator > 0,
      inclusion_count / inclusion_denominator, NA_real_))
  attr(participant_inclusion$.row_id, "label") <- "Row ID"
  if (!is.null(noise_label)) participant_inclusion <- dplyr::filter(
    participant_inclusion, .data$Cluster != noise_label)
  cluster_inclusion <- if (nrow(participant_inclusion)) participant_inclusion %>%
    dplyr::group_by(.data$Cluster) %>%
    dplyr::summarise(
      MeanInclusion = mean(.data$InclusionProbability, na.rm = TRUE),
      P05Inclusion = as.numeric(stats::quantile(.data$InclusionProbability, .05, na.rm = TRUE)),
      MinInclusion = min(.data$InclusionProbability, na.rm = TRUE),
      .groups = "drop") else dplyr::tibble()
  if (length(valid_reference) > coassignment_limit) {
    return(list(participant_inclusion = participant_inclusion,
      cluster_inclusion = cluster_inclusion,
      coassignment = list(status = "skipped", reason = paste0(
        "Complete-case n exceeds coassignment_limit (", coassignment_limit, ")."),
        matrix = NULL, .row_id = LabelRowID(row_id[valid_reference]))))
  }
  coassignment <- matrix(0, nrow = length(valid_reference), ncol = length(valid_reference))
  denominator <- matrix(0, nrow = length(valid_reference), ncol = length(valid_reference))
  for (result in successful) {
    labels <- result[valid_reference]
    eligible <- !is.na(labels)
    if (!is.null(noise_label)) eligible <- eligible & labels != noise_label
    if (!any(eligible)) next
    denominator[eligible, eligible] <- denominator[eligible, eligible] + 1
    coassignment[eligible, eligible] <- coassignment[eligible, eligible] +
      outer(labels[eligible], labels[eligible], FUN = "==")
  }
  coassignment <- ifelse(denominator > 0, coassignment / denominator, NA_real_)
  diag(coassignment) <- ifelse(diag(denominator) > 0, 1, NA_real_)
  coassignment_row_id <- LabelRowID(row_id[valid_reference])
  list(participant_inclusion = participant_inclusion,
    cluster_inclusion = cluster_inclusion,
    coassignment = list(status = "available", reason = NA_character_,
      matrix = coassignment, .row_id = coassignment_row_id))
}

.ClusterMethod <- function(method) {
  if (length(method) > 1L) method <- method[[1]]
  match.arg(method, c("exploratory", "finalize"))
}

.ValidateClusterStability <- function(stability_resamples, seed_stability,
    stability_progress, stability_cores = NULL) {
  if (!is.numeric(stability_resamples) || length(stability_resamples) != 1L ||
      is.na(stability_resamples) || stability_resamples < 0 ||
      stability_resamples != as.integer(stability_resamples)) {
    stop("stability_resamples must be a single non-negative integer.")
  }
  if (!is.numeric(seed_stability) || length(seed_stability) != 1L ||
      is.na(seed_stability) || !is.finite(seed_stability)) {
    stop("seed_stability must be a single finite number.")
  }
  if (!is.logical(stability_progress) || length(stability_progress) != 1L ||
      is.na(stability_progress)) {
    stop("stability_progress must be TRUE or FALSE.")
  }
  .ValidateClusterStabilityCores(stability_cores)
  as.integer(stability_resamples)
}

.ValidateClusterStabilityCores <- function(stability_cores) {
  if (!is.null(stability_cores) &&
      (!is.numeric(stability_cores) || length(stability_cores) != 1L ||
       is.na(stability_cores) || !is.finite(stability_cores) ||
       stability_cores < 1 || stability_cores != as.integer(stability_cores))) {
    stop("stability_cores must be NULL or a single positive integer.", call. = FALSE)
  }
  invisible(TRUE)
}

.ClusterSystemMemory <- function() {
  memory <- if (requireNamespace("ps", quietly = TRUE)) tryCatch(ps::ps_system_memory(), error = function(e) NULL)
  available <- if (!is.null(memory$avail)) memory$avail else memory$available
  if (is.null(memory) || is.null(memory$total) || is.null(available) ||
      !is.finite(memory$total) || !is.finite(available) ||
      memory$total <= 0 || available <= 0) {
    return(list(total_bytes = NA_real_, available_bytes = NA_real_))
  }
  list(total_bytes = as.numeric(memory$total),
    available_bytes = as.numeric(available))
}

.EstimateClusterStabilityMemory <- function(n, p, method = "generic",
    som_nodes = NULL, ward_n = NULL, subsample_fraction = .90) {
  n_refit <- max(2, floor(as.numeric(n) * subsample_fraction))
  p <- max(1, as.integer(p))
  mib <- 1024^2
  # Eight dense n x p doubles cover the scaled data, projection, temporary
  # matrices, and conservative copies held by R/method backends.
  dense_work_bytes <- 8 * n_refit * p * 8
  base_bytes <- 256 * mib
  fit_bytes <- 64 * mib
  method <- match.arg(method, c("generic", "som_mclust", "mclust", "kmeans",
    "pca", "mca_mclust", "latent_class", "hdbscan", "ward_rf",
    "gower_pam", "som_hdbscan", "hierarchical", "som_hierarchical", "som_kmeans"))
  method_bytes <- switch(method,
    som_mclust = {
      nodes <- if (is.null(som_nodes) || !is.finite(som_nodes)) 100 else som_nodes
      64 * mib + 4 * nodes * p * 8
    },
    som_hdbscan = {
      nodes <- if (is.null(som_nodes) || !is.finite(som_nodes)) 100 else som_nodes
      64 * mib + 4 * nodes * p * 8
    },
    som_hierarchical = {
      nodes <- if (is.null(som_nodes) || !is.finite(som_nodes)) 100 else som_nodes
      64 * mib + 4 * nodes * p * 8 + 3 * 8 * nodes^2
    },
    hierarchical = 3 * 8 * n_refit^2,
    som_kmeans = {
      nodes <- if (is.null(som_nodes) || !is.finite(som_nodes)) 100 else som_nodes
      64 * mib + 4 * nodes * p * 8 + 3 * p^2 * 8 + 1.5 * nodes^2 * 8
    },
    mclust = 64 * mib + n_refit * p * 8,
    pca = 64 * mib + p * p * 8,
    mca_mclust = 96 * mib + n_refit * p * 8,
    latent_class = 64 * mib + n_refit * p * 16,
    kmeans = 32 * mib + n_refit * p * 8,
    hdbscan = 1.5 * 8 * n_refit^2,
    ward_rf = {
      ward_rows <- min(n_refit, if (is.null(ward_n) || !is.finite(ward_n)) 6000 else ward_n)
      128 * mib + 1.5 * 8 * ward_rows^2
    },
    gower_pam = 1.5 * 8 * n_refit^2,
    generic = 0
  )
  list(method = method, retained_n = as.integer(n_refit), variables = p,
    base_bytes = base_bytes, dense_work_bytes = dense_work_bytes,
    method_bytes = method_bytes,
    bytes_per_worker = as.numeric(base_bytes + dense_work_bytes + fit_bytes + method_bytes),
    pairwise_memory = method %in% c("hdbscan", "ward_rf", "gower_pam", "hierarchical", "som_hierarchical"))
}

.ResolveClusterStabilityCores <- function(stability_cores, resamples,
    n = NULL, p = NULL, method = "generic", som_nodes = NULL,
    ward_n = NULL, subsample_fraction = .90) {
  .ValidateClusterStabilityCores(stability_cores)
  requested_cores <- if (is.null(stability_cores)) "automatic" else
    as.character(as.integer(stability_cores))
  detected_cores <- suppressWarnings(parallel::detectCores(logical = FALSE))
  if (is.na(detected_cores) || detected_cores < 1L) detected_cores <- 1L
  available_cores <- parallelly::availableCores()
  if (is.na(available_cores) || available_cores < 1L) available_cores <- 1L
  cpu_cap <- min(max(1L, as.integer(detected_cores) - 1L),
    as.integer(available_cores), max(1L, as.integer(resamples)))
  estimate <- .EstimateClusterStabilityMemory(
    n = if (is.null(n)) 2L else n,
    p = if (is.null(p)) 1L else p,
    method = method, som_nodes = som_nodes, ward_n = ward_n,
    subsample_fraction = subsample_fraction)
  memory <- .ClusterSystemMemory()
  safe_budget <- if (is.finite(memory$total_bytes) && is.finite(memory$available_bytes)) {
    min(0.50 * memory$total_bytes, 0.75 * memory$available_bytes)
  } else NA_real_
  memory_cap <- if (is.finite(safe_budget) && estimate$bytes_per_worker > 0) {
    max(1L, floor(safe_budget / estimate$bytes_per_worker))
  } else 1L
  automatic_cap <- if (estimate$pairwise_memory) 1L else memory_cap
  worker_policy <- if (is.null(stability_cores)) {
    if (estimate$pairwise_memory) "automatic_pairwise_serial" else "automatic_memory_capped"
  } else "user_requested"
  resolved_cores <- if (is.null(stability_cores)) {
    min(cpu_cap, automatic_cap)
  } else {
    min(as.integer(stability_cores), as.integer(available_cores),
      max(1L, as.integer(resamples)))
  }
  resolved_cores <- max(1L, as.integer(resolved_cores))
  estimated_total <- estimate$bytes_per_worker * resolved_cores
  if (!is.null(stability_cores) && is.finite(safe_budget) && estimated_total > safe_budget) {
    warning("Requested stability_cores = ", resolved_cores,
      " is estimated to require ", format(round(estimated_total / 1024^3, 2), nsmall = 2),
      " GiB, exceeding the safe memory budget of ",
      format(round(safe_budget / 1024^3, 2), nsmall = 2), " GiB.",
      if (estimate$pairwise_memory) " This pairwise-memory method is recommended to run serially." else "",
      call. = FALSE)
  } else if (!is.null(stability_cores) && estimate$pairwise_memory && resolved_cores > 1L) {
    warning("Requested parallel refits for a pairwise-memory method. Serial execution is recommended.",
      call. = FALSE)
  }
  c(list(requested = requested_cores, resolved = resolved_cores,
    worker_policy = worker_policy, cpu_cap = as.integer(cpu_cap),
    memory_cap = as.integer(memory_cap), safe_memory_budget_bytes = safe_budget,
    physical_memory_bytes = memory$total_bytes,
    available_memory_bytes = memory$available_bytes,
    estimated_total_bytes = estimated_total), estimate)
}

.ClusterParallelMap <- function(indices, fn, cores) {
  # A multisession worker loads the installed namespace, not the objects
  # currently supplied by devtools::load_all(). During source-tree testing,
  # use the deterministic serial path so a worker cannot silently execute an
  # earlier installed implementation. Installed package runs still use the
  # requested parallel backend.
  namespace_path <- tryCatch(getNamespaceInfo(asNamespace("SciDataReportR"), "path"),
    error = function(e) NA_character_)
  if (!is.na(namespace_path) && file.exists(file.path(namespace_path, ".git"))) {
    cores <- 1L
  }
  if (cores <= 1L || length(indices) <= 1L) {
    results <- lapply(indices, fn)
    attr(results, "backend") <- "serial"
    attr(results, "resolved_cores") <- 1L
    return(results)
  }
  if (!requireNamespace("future", quietly = TRUE) ||
      !requireNamespace("future.apply", quietly = TRUE)) {
    stop("Packages 'future' and 'future.apply' are required for parallel stability refits.",
      call. = FALSE)
  }
  used_parallel <- TRUE
  results <- tryCatch({
    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)
    future::plan(future::multisession, workers = cores)
    # Stability callers derive and set every sampling/model seed inside `fn`.
    # Do not let future's per-worker stream replace that deterministic policy.
    future.apply::future_lapply(indices, fn, future.seed = NULL)
  }, error = function(error) {
    used_parallel <<- FALSE
    warning("Parallel stability workers could not be started; using serial refits. ",
      conditionMessage(error), call. = FALSE)
    lapply(indices, fn)
  })
  backend <- if (used_parallel) "future_multisession" else "serial"
  if (is.null(attr(results, "backend"))) attr(results, "backend") <- backend
  if (is.null(attr(results, "resolved_cores"))) {
    attr(results, "resolved_cores") <- if (identical(backend, "serial")) 1L else cores
  }
  results
}

# Reject settings from the opposite lifecycle explicitly. `missing()` is
# evaluated by each public constructor so even an explicitly supplied default
# is caught rather than silently ignored.
.ValidateClusterLifecycle <- function(method, exploratory, finalized) {
  wrong <- if (identical(method, "finalize")) exploratory else finalized
  wrong <- names(wrong)[unlist(wrong)]
  if (length(wrong)) {
    expected <- if (identical(method, "finalize")) "exploratory" else "finalize"
    stop(
      "method = '", method, "' cannot be combined with ",
      paste(wrong, collapse = ", "), ". These settings belong to method = '",
      expected, "'.", call. = FALSE)
  }
}

# Record enough context to reproduce a fitted phenotype model without making
# callers reverse-engineer it from nested engine objects.
.ClusterSpecification <- function(method, variables, seeds = list(),
    preprocessing = list(), candidate_grid = NULL, selected = list(),
    complete_rows = NULL, support = list()) {
  seeds <- .ClusterMetadataAliases(seeds)
  versions <- vapply(c("SciDataReportR", "mclust", "cluster", "dbscan", "poLCA",
                       "kohonen", "aweSOM"), function(package) {
    if (requireNamespace(package, quietly = TRUE))
      as.character(utils::packageVersion(package)) else NA_character_
  }, character(1))
  list(
    method = method, variables = variables, seeds = seeds,
    # RNGkind() records R's uniform, normal, and sampling generators.
    rng_kind = RNGkind(), preprocessing = preprocessing,
    candidate_grid = candidate_grid, selected = selected,
    fitted_at = Sys.time(), package_versions = versions,
    n_rows = if (is.null(complete_rows)) NA_integer_ else length(complete_rows),
    n_complete = if (is.null(complete_rows)) NA_integer_ else sum(complete_rows),
    support = support)
}

.ClusterProjectionContract <- function(individual, summary, by_cluster,
    out_of_support = dplyr::tibble(), policy = list(), plots = list()) {
  list(individual = individual, summary = summary, by_cluster = by_cluster,
       out_of_support = out_of_support, policy = policy, plots = plots,
       # Backward-compatible names retained until the next major release.
       fit_class = individual[["FitClass"]])
}

.CombineClusterStabilities <- function(stabilities, resamples, seed) {
  if (!length(stabilities)) return(NULL)
  settings <- stabilities[[1]]$settings
  list(
    settings = list(resamples = as.integer(resamples), seed = seed,
      refit_scope = settings$refit_scope,
      comparison_scope = settings$comparison_scope,
      resample_type = settings$resample_type,
      resample_fraction = settings$resample_fraction,
      coassignment_limit = settings$coassignment_limit,
      noise_policy = settings$noise_policy,
      requested_cores = settings$requested_cores,
      resolved_cores = settings$resolved_cores,
      backend = settings$backend,
      worker_policy = settings$worker_policy,
      estimated_bytes_per_worker = settings$estimated_bytes_per_worker,
      estimated_total_bytes = settings$estimated_total_bytes,
      physical_memory_bytes = settings$physical_memory_bytes,
      available_memory_bytes = settings$available_memory_bytes,
      safe_memory_budget_bytes = settings$safe_memory_budget_bytes,
      memory_method = settings$memory_method),
    replicates = dplyr::bind_rows(lapply(stabilities, `[[`, "replicates")),
    cluster_recovery = dplyr::bind_rows(lapply(stabilities, `[[`, "cluster_recovery")),
    summary = dplyr::bind_rows(lapply(stabilities, `[[`, "summary")),
    failures = dplyr::bind_rows(lapply(stabilities, `[[`, "failures")),
    participant_inclusion = dplyr::bind_rows(lapply(stabilities, `[[`, "participant_inclusion")),
    cluster_inclusion = dplyr::bind_rows(lapply(stabilities, `[[`, "cluster_inclusion")),
    coassignment = if (length(stabilities) == 1L) stabilities[[1]]$coassignment else
      lapply(stabilities, `[[`, "coassignment")
  )
}

.ClusterAHP <- function(fit_table, higher = character(), lower = character(), setting = "candidate") {
  scale_metric <- function(x, high) {
    valid <- is.finite(x)
    out <- rep(NA_real_, length(x))
    if (sum(valid) == 1L) out[valid] <- 1 else if (sum(valid) > 1L) {
      r <- range(x[valid]); out[valid] <- if (diff(r) == 0) 1 else (x[valid] - r[[1]]) / diff(r)
      if (!high) out[valid] <- 1 - out[valid]
    }
    out
  }
  metrics <- intersect(c(higher, lower), names(fit_table))
  fit_table <- .SetClusterMetricDirection(fit_table,
    intersect(higher, metrics), intersect(lower, metrics))
  for (metric in metrics) fit_table[[paste0(metric, "_scaled")]] <- scale_metric(fit_table[[metric]], metric %in% higher)
  scaled <- grep("_scaled$", names(fit_table), value = TRUE)
  fit_table$ahp_index <- if (length(scaled)) rowMeans(as.matrix(fit_table[scaled]), na.rm = TRUE) else NA_real_
  fit_table$ahp_index[is.nan(fit_table$ahp_index)] <- NA_real_
  fit_table$Recommended <- FALSE
  if (any(is.finite(fit_table$ahp_index))) fit_table$Recommended[which.max(fit_table$ahp_index)] <- TRUE
  recommendation <- if (any(fit_table$Recommended)) {
    row <- fit_table[which(fit_table$Recommended)[1], , drop = FALSE]
    identifiers <- intersect(c("Model", "Classes", "MinPts", "Epsilon"), names(row))
    description <- paste(vapply(identifiers, function(name) {
      paste0(name, " = ", format(row[[name]][[1]], trim = TRUE))
    }, character(1)), collapse = ", ")
    paste0("AHP-style review recommends ", setting,
      if (nzchar(description)) paste0(" (", description, ")") else "",
      ". Review this advisory choice alongside the candidate plots.")
  } else "No candidate had sufficient finite metrics for an AHP-style recommendation."
  list(fit_table = fit_table, AHP = list(ahp_index = fit_table$ahp_index,
    ahp_best_row = fit_table[fit_table$Recommended, , drop = FALSE], recommendation = recommendation))
}

# A participant subsample can drop a rare category entirely, and a model refit on that
# sample then has no coefficient for it, so projecting the original cohort
# fails and the replicate is wasted. Swap a carrying row back in for any level
# the draw missed; this keeps every replicate usable at a negligible cost to
# the subsample.
.PreserveResampleLevels <- function(data, sampled, variables) {
  if (!length(variables)) return(sampled)
  for (variable in variables) {
    values <- data[[variable]]
    if (!is.factor(values) && !is.character(values)) next
    required <- if (is.factor(values)) levels(values) else
      unique(as.character(values[!is.na(values)]))
    present <- unique(as.character(values[sampled]))
    missing_levels <- setdiff(required, present)
    for (level in missing_levels) {
      donors <- which(as.character(values) == level)
      if (!length(donors)) next
      sampled[sample.int(length(sampled), 1L)] <- donors[
        sample.int(length(donors), 1L)]
    }
  }
  sampled
}

.ClusterSubsampleStability <- function(data, reference, fit_subset,
    resamples = 0L, seed = 23492L, candidate = list(), noise_label = NULL,
    progress = FALSE, preserve_levels = character(),
    coassignment_limit = 2000L, subsample_fraction = .90,
    stability_cores = NULL, memory_method = "generic", som_nodes = NULL,
    ward_n = NULL, memory_variables = NULL) {
  data <- .AddClusterRowID(data)
  if (!is.numeric(resamples) || length(resamples) != 1L || is.na(resamples) ||
      resamples < 0 || resamples != as.integer(resamples)) {
    stop("stability_resamples must be a single non-negative integer.")
  }
  resamples <- as.integer(resamples)
  if (resamples < 1L) return(NULL)
  memory_p <- if (is.null(memory_variables)) max(1L, ncol(data) - 1L) else
    length(memory_variables)
  core_settings <- .ResolveClusterStabilityCores(stability_cores, resamples,
    n = nrow(data), p = memory_p, method = memory_method,
    som_nodes = som_nodes, ward_n = ward_n,
    subsample_fraction = subsample_fraction)
  valid_reference <- which(!is.na(reference))
  # HDBSCAN can legitimately label every reference participant as noise.  It
  # still needs a reproducible subsample/refit record, even though no ARI can
  # be calculated without non-noise reference labels.
  sampling_pool <- if (length(valid_reference) >= 2L) valid_reference else
    seq_len(nrow(data))
  set.seed(seed)
  sampling_seeds <- sample.int(.Machine$integer.max, resamples)
  model_seeds <- sample.int(.Machine$integer.max, resamples)
  if (isTRUE(progress)) {
    message("Running ", resamples, " stability refits with ",
      core_settings$resolved, " worker", if (core_settings$resolved == 1L) "" else "s", ".")
  }
  replicate_results <- .ClusterParallelMap(seq_len(resamples), function(replicate) {
    set.seed(sampling_seeds[[replicate]])
    sample_n <- min(length(sampling_pool), max(2L,
      floor(length(sampling_pool) * subsample_fraction)))
    sampled <- sample(sampling_pool, sample_n, replace = FALSE)
    sampled <- .PreserveResampleLevels(data, sampled, preserve_levels)
    df_Subset <- data[sampled, , drop = FALSE]
    result <- tryCatch(
      fit_subset(df_Subset, model_seeds[[replicate]]), error = function(e) e)
    if (inherits(result, "error")) {
      return(list(
        replicate = dplyr::tibble(
          Replicate = replicate, SamplingSeed = sampling_seeds[[replicate]],
          ModelSeed = model_seeds[[replicate]],
          ARI = NA_real_, NoiseSensitivity = NA_real_, NoiseSpecificity = NA_real_,
          Status = "failed", Error = conditionMessage(result)),
        recovery = NULL, assignment = NULL))
    }
    if (!is.data.frame(result) ||
        !all(c(".row_id", "Cluster") %in% names(result))) {
      stop("fit_subset must return a data frame containing .row_id and Cluster.")
    }
    if (anyNA(result$.row_id) || anyDuplicated(result$.row_id)) {
      stop("fit_subset returned missing or duplicated .row_id values.")
    }
    reference_subset <- dplyr::tibble(
      .row_id = data$.row_id[sampled], ReferenceCluster = reference[sampled])
    comparison <- dplyr::left_join(
      reference_subset,
      dplyr::transmute(
        result, .row_id = .data$.row_id, RefitCluster = .data$Cluster),
      by = ".row_id", relationship = "one-to-one")
    compare <- !is.na(comparison$ReferenceCluster) & !is.na(comparison$RefitCluster)
    ari <- if (sum(compare) > 1L && requireNamespace("mclust", quietly = TRUE)) {
      mclust::adjustedRandIndex(
        comparison$ReferenceCluster[compare], comparison$RefitCluster[compare])
    } else NA_real_
    noise_sensitivity <- noise_specificity <- NA_real_
    if (!is.null(noise_label) && any(compare)) {
      truth_noise <- comparison$ReferenceCluster[compare] == noise_label
      result_noise <- comparison$RefitCluster[compare] == noise_label
      noise_sensitivity <- if (any(truth_noise)) mean(result_noise[truth_noise]) else NA_real_
      noise_specificity <- if (any(!truth_noise)) mean(!result_noise[!truth_noise]) else NA_real_
    }
    recovery <- .ClusterJaccard(
      comparison$ReferenceCluster[compare], comparison$RefitCluster[compare],
      noise_label = noise_label)
    if (nrow(recovery)) recovery <- dplyr::mutate(recovery, Replicate = replicate)
    assignment_full <- rep(NA_integer_, nrow(data))
    assignment_full[match(comparison$.row_id, data$.row_id)] <- comparison$RefitCluster
    list(
      replicate = dplyr::tibble(
        Replicate = replicate, SamplingSeed = sampling_seeds[[replicate]],
        ModelSeed = model_seeds[[replicate]], ARI = ari,
        NoiseSensitivity = noise_sensitivity, NoiseSpecificity = noise_specificity,
        Status = "success", Error = NA_character_),
      recovery = if (nrow(recovery)) recovery else NULL,
      assignment = assignment_full)
  }, cores = core_settings$resolved)
  stability_backend <- attr(replicate_results, "backend")
  resolved_cores <- attr(replicate_results, "resolved_cores")
  if (isTRUE(progress) && identical(stability_backend, "future_multisession")) {
    message("Completed ", resamples, " parallel stability refits.")
  }
  replicates <- dplyr::bind_rows(lapply(replicate_results, `[[`, "replicate"))
  cluster_recovery <- dplyr::bind_rows(lapply(replicate_results, `[[`, "recovery"))
  assignments <- lapply(replicate_results, `[[`, "assignment")
  successful <- dplyr::filter(replicates, .data$Status == "success")
  cluster_jaccard <- if (nrow(cluster_recovery)) cluster_recovery %>%
    dplyr::group_by(.data$Cluster) %>%
    dplyr::summarise(MeanJaccard = mean(.data$Jaccard, na.rm = TRUE),
      .groups = "drop") else dplyr::tibble()
  SafeMean <- function(x) if (any(is.finite(x))) mean(x, na.rm = TRUE) else NA_real_
  SafeQuantile <- function(x, probability) {
    if (any(is.finite(x))) as.numeric(stats::quantile(
      x, probability, na.rm = TRUE)) else NA_real_
  }
  summary <- dplyr::tibble(
    StabilitySuccessRate = mean(replicates$Status == "success"),
    StabilityARI_Mean = SafeMean(successful$ARI),
    StabilityARI_P05 = SafeQuantile(successful$ARI, .05),
    StabilityJaccard_Mean = if (nrow(cluster_jaccard))
      SafeMean(cluster_jaccard$MeanJaccard) else NA_real_,
    StabilityJaccard_Min = if (nrow(cluster_jaccard) &&
      any(is.finite(cluster_jaccard$MeanJaccard)))
      min(cluster_jaccard$MeanJaccard, na.rm = TRUE) else NA_real_,
    NoiseSensitivity = SafeMean(successful$NoiseSensitivity),
    NoiseSpecificity = SafeMean(successful$NoiseSpecificity))
  summary$ReproducibilityScore <- rowMeans(summary[c("StabilityARI_Mean", "StabilityJaccard_Mean")], na.rm = TRUE)
  summary$ReproducibilityScore[is.nan(summary$ReproducibilityScore)] <- NA_real_
  diagnostics <- .ClusterStabilityDiagnostics(
    reference, assignments, valid_reference, data$.row_id, noise_label,
    coassignment_limit)
  for (name in names(candidate)) {
    replicates[[name]] <- candidate[[name]]
    if (nrow(cluster_recovery)) cluster_recovery[[name]] <- candidate[[name]]
    summary[[name]] <- candidate[[name]]
  }
  list(settings = list(resamples = resamples, seed = seed,
    refit_scope = "full_pipeline_in_sample",
    comparison_scope = "sampled_participants",
    resample_type = "subsample_without_replacement",
    resample_fraction = subsample_fraction,
    coassignment_limit = coassignment_limit, noise_policy = if (is.null(noise_label))
      "all clusters included" else
      "noise included in ARI and excluded from phenotype Jaccard",
    requested_cores = core_settings$requested,
    resolved_cores = resolved_cores,
    backend = stability_backend,
    worker_policy = core_settings$worker_policy,
    estimated_bytes_per_worker = core_settings$bytes_per_worker,
    estimated_total_bytes = core_settings$estimated_total_bytes,
    physical_memory_bytes = core_settings$physical_memory_bytes,
    available_memory_bytes = core_settings$available_memory_bytes,
    safe_memory_budget_bytes = core_settings$safe_memory_budget_bytes,
    memory_method = core_settings$method),
    replicates = replicates,
    cluster_recovery = cluster_recovery, summary = summary,
    failures = dplyr::filter(replicates, .data$Status != "success"),
    participant_inclusion = diagnostics$participant_inclusion,
    cluster_inclusion = diagnostics$cluster_inclusion,
    coassignment = diagnostics$coassignment)
}

.ClusterOutput <- function(prep, cluster, ClusterVariableName, individual, ModelInfo,
    Stability = NULL) {
  cluster_full <- rep(NA_integer_, nrow(prep$data))
  cluster_full[prep$complete_rows] <- as.integer(cluster)
  df_out <- prep$data
  if (ClusterVariableName %in% names(df_out)) message("Overwriting existing column '", ClusterVariableName, "'.")
  df_out[[ClusterVariableName]] <- cluster_full
  individual <- dplyr::mutate(
    individual, .row_id = prep$data$.row_id, Cluster = cluster_full, .before = 1)
  attr(individual$.row_id, "label") <- "Row ID"
  for (column in names(individual)) df_out[[column]] <- individual[[column]]
  list(DataWithClusters = df_out, ModelFit = list(individual = individual),
       ModelInfo = ModelInfo, Stability = Stability)
}

# Keep descriptive training distances and plots separate from the held-out
# reference used for person-level novelty.
.ClusterFitDiagnostics <- function(individual, distance_var, distance_label, noise_label = 0L) {
  distance <- individual[[distance_var]]
  values <- distance[is.finite(distance)]
  reference <- if (length(values)) list(mean = mean(values), median = stats::median(values),
    sd = stats::sd(values), p90 = unname(stats::quantile(values, .9)),
    p95 = unname(stats::quantile(values, .95)), p99 = unname(stats::quantile(values, .99))) else list()
  by_cluster <- individual %>% dplyr::filter(!is.na(.data$Cluster), is.finite(.data[[distance_var]])) %>%
    dplyr::group_by(.data$Cluster) %>% dplyr::summarise(n = dplyr::n(),
      mean_distance = mean(.data[[distance_var]]), median_distance = stats::median(.data[[distance_var]]), .groups = "drop")
  list(distance_reference = reference,
    overall_fit_summary = tibble::tibble(n = as.integer(length(values)),
      mean_distance = if (length(values)) mean(values) else NA_real_,
      median_distance = if (length(values)) stats::median(values) else NA_real_,
      sd_distance = if (length(values) > 1) stats::sd(values) else NA_real_),
    cluster_fit_summary = by_cluster,
    plots = .ClusterDistancePlots(individual, distance_var, distance_label,
      prefix = "Training", noise_label = noise_label))
}

.ClusterModelFit <- function(individual, confidence_var, confidence_label,
    threshold = NULL, prefix = "Training", noise_label = 0L, bounded = TRUE) {
  list(individual = individual,
       plots = .ClusterConfidencePlots(
         individual, confidence_var, confidence_label, threshold = threshold,
         prefix = prefix, noise_label = noise_label, bounded = bounded))
}

# Summarize projected distances; the public boundary applies calibrated labels.
.ClusterProjectionFit <- function(individual, reference, distance_var,
    distance_label, confidence_var = NULL, training_cluster = NULL, noise_label = 0L) {
  usable <- is.finite(individual[[distance_var]])
  summary <- tibble::tibble(n = as.integer(sum(usable)),
    mean_distance = if (any(usable)) mean(individual[[distance_var]][usable]) else NA_real_,
    median_distance = if (any(usable)) stats::median(individual[[distance_var]][usable]) else NA_real_)
  by_cluster <- individual %>% dplyr::filter(!is.na(.data$Cluster), is.finite(.data[[distance_var]])) %>%
    dplyr::group_by(.data$Cluster) %>% dplyr::summarise(n = dplyr::n(),
      mean_distance = mean(.data[[distance_var]]), .groups = "drop")
  out <- .ClusterProjectionContract(individual, summary, by_cluster,
    policy = list(distance_diagnostics = "Descriptive only; person fit comes from cross-fitted NoveltyP and boundary flags."),
    plots = .ClusterDistancePlots(individual, distance_var, distance_label,
      prefix = "Projected", noise_label = noise_label))
  out$distance_reference <- reference
  out$overall_fit_summary <- summary
  out$cluster_fit_summary <- by_cluster
  out
}

.MclustCandidate <- function(X, k, model) {
  model <- .ResolveMclustModels(model, "model")
  model_name <- unname(.MclustModelNames[as.character(model)])
  # This pipeline reports neither the BLRT nor bootstrap standard errors, so
  # tidyLPA's per-fit bootstraps (100 resamples each by default) are skipped
  tidy_fit <- tryCatch(
    suppressWarnings(.FitTidyLPAMclust(X, k, model, nboot = 0L)),
    error = function(e) e
  )
  if (inherits(tidy_fit, "error")) {
    return(list(fit = NULL, error = conditionMessage(tidy_fit)))
  }
  profile <- if (inherits(tidy_fit, "tidyLPA") && length(tidy_fit) == 1L) {
    tidy_fit[[1]]
  } else NULL
  fit <- if (is.null(profile)) NULL else profile$model
  if (is.null(fit) || is.null(fit$classification) || is.null(fit$G)) {
    return(list(fit = NULL, error = "tidyLPA returned no usable mclust classification."))
  }
  entropy <- if (!is.null(fit$z)) {
    p <- pmax(fit$z, .Machine$double.eps)
    1 - (-sum(p * log(p)) / (nrow(p) * log(ncol(p))))
  } else NA_real_
  cluster_sizes <- tabulate(fit$classification, nbins = fit$G)
  list(fit = fit, tidy_fit = tidy_fit, error = NA_character_, row = dplyr::tibble(
    Model = model, ModelName = model_name,
    ModelLabel = unname(.MclustModelLabels[as.character(model)]),
    Classes = as.integer(fit$G), BIC = -fit$bic,
    ICL = if (is.null(fit$icl)) NA_real_ else -fit$icl,
    AIC = -2 * fit$loglik + 2 * fit$df, LogLik = fit$loglik, Entropy = entropy,
    MinClusterN = min(cluster_sizes),
    SizeBalance = min(cluster_sizes) / max(cluster_sizes),
    MaxUncertainty = max(fit$uncertainty, na.rm = TRUE)
  ))
}

#' Fit a projectable Gaussian-mixture clustering model
#'
#' @description Fit a Gaussian mixture model to identify groups with different means or covariance
#'   patterns.
#'
#' @section Data requirements:
#' Name ordered factors explicitly in `variables` to include them. The model uses
#' their level ranks and applies the same ranks to new participants.
#'
#' Use one row per participant and one numeric column per measurement. Standardize
#'   measurements recorded in different units.
#'
#' @section Choosing the number of clusters:
#' Use `method = "exploratory"` to compare cluster counts in `k_range` and covariance
#'   structures in `models`. Use `method = "finalize"` with `final_k` and `final_model`
#'   to fit the selected solution.
#'
#' @section Evaluating cluster quality:
#' Compare information criteria, cluster sizes and posterior membership
#'   probabilities. Check for participants with similar probabilities in two groups.
#'   Use `stability_resamples` to assess how often the groups recur in subsamples.
#'
#' @section Assigning new participants:
#' Pass the fitted model and the new data to [Cluster_Project()]. Calculate
#'   membership probabilities under the fitted mixture and assign the most likely
#'   group.
#'
#' @section Limitations:
#' Small groups may have too few observations to estimate a separate covariance
#'   matrix.
#'
#' @references
#' `tidyLPA::estimate_profiles()` fits the Gaussian mixture models with
#' `mclust`.
#'
#' Rosenberg J, Beymer P, Anderson D, Van Lissa C, Schmidt J (2018).
#' tidyLPA: An R Package to Easily Carry Out Latent Profile Analysis (LPA)
#' Using Open-Source or Commercial Software. Journal of Open Source
#' Software, 3(30), 978. \doi{10.21105/joss.00978}
#'
#' Scrucca L, Fraley C, Murphy TB, Raftery AE (2023). Model-Based
#' Clustering, Classification, and Density Estimation Using mclust in R.
#' Chapman and Hall/CRC. ISBN 978-1032234953. \doi{10.1201/9781003277965}
#'
#' Scrucca L, Fop M, Murphy TB, Raftery AE. mclust 5: Clustering,
#' classification and density estimation using Gaussian finite mixture models.
#' *J Stat Softw.* 2016;71(4):1-29. \doi{10.18637/jss.v071.i04}
#'
#' @param data Data frame containing numeric clustering variables.
#' @param variables Variables used for clustering.
#' @param method Either `"exploratory"` or `"finalize"`.
#' @param k_range Candidate cluster counts in exploratory mode.
#' @param models Numeric tidyLPA mclust model IDs. The supported models are:
#'   `1` (EEI), equal variance and zero covariance; `2` (VVI), varying
#'   variance and zero covariance; `3` (EEE), equal variance and equal
#'   covariance; and `6` (VVV), varying variance and varying covariance.
#'   Zero-covariance models assume conditional independence between variables
#'   within each cluster. Equal parameters are shared across clusters; varying
#'   parameters are estimated separately for each cluster. Models 4 and 5
#'   require OpenMx and are not supported by these pipelines.
#' @param final_k,final_model Finalized cluster count and numeric model ID.
#' @param ZScoreType Frozen numeric preprocessing. `Scaling` is a compatibility alias.
#' @param Scaling Compatibility alias for `ZScoreType`.
#' @param ClusterVariableName Output cluster column name.
#' @param seed Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
#' @param stability_resamples Number of 90% participant subsample refits used
#'   to estimate candidate reproducibility. Subsamples are drawn without
#'   replacement. Use `0` to disable stability analysis.
#' @param stability_progress Whether to print subsample progress messages.
#' @param stability_cores Number of workers for stability refits. `NULL` uses
#'   a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of
#'   available RAM. Explicit values warn when their estimated memory exceeds
#'   this budget.
#' @inheritSection cluster-stability-output Stability output
#' @return A projectable mixture model. `ModelInfo$fit_table` contains BIC,
#'   ICL, entropy, uncertainty, and subsample stability metrics. `BIC` and
#'   `ICL` are reported as negative mclust criteria, where lower is
#'   better; `AIC` is reported on the conventional scale, where lower is
#'   better. With p fitted parameters and n fitted people, AIC = -2 LogLik + 2p,
#'   BIC = -2 LogLik + p log(n), and ICL = BIC + 2 times classification entropy
#'   (minus the sum of log maximum posterior probabilities). LogLik is shown
#'   higher-is-better. Backend model objects retain mclust's original signs.
#'   Entropy is higher-is-better classification separation and maximum
#'   uncertainty is lower-is-better. Shared stability fields are defined in the clustering
#'   reference vignette.
#'   `ModelInfo$AHP` the advisory recommendation. Figures sit beside what they
#'   describe: `fit_plot` reviews candidates; `ModelInfo$plots` holds `bic`,
#'   `icl`, `entropy`, `centre_heatmap`, `centre_profile`, and `profiles`;
#'   `ModelInfo$FitDiagnostics$plots` holds the Mahalanobis distance
#'   histogram;
#'   `ModelFit$plots` holds posterior-confidence figures; and `Stability$plots`
#'   holds cluster-recovery and complementary stability diagnostics.
#' @inheritSection cluster-native-output Native output scheme
#' @param k Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
#' @param model Selected covariance-model number for finalize; do not also supply final_model.
#' @param boundary_margin_threshold Boundary diagnostic threshold: margin below this value (default 0.2). Defines boundary membership after the cross-fitted distance-fit priority.
#' @param boundary_entropy_threshold Boundary diagnostic threshold: normalized entropy above this value (default 0.6). Defines boundary membership after the cross-fitted distance-fit priority.
#' @export
#' @param crossfit_folds Balanced held-out novelty folds (default 5L). Only the
#'   selected returned model is calibrated; each fold refits the finalized
#'   specification and preprocessing without re-selection. Candidate, stability
#'   and benchmark refits do not recursively calibrate.
#' @seealso [Cluster_Project()],
#'   [Cluster_CompareModels()],
#'   [Cluster_CompareMethodStability()]
CreateClusterModel_MClust <- function (data, variables = NULL, method = c("exploratory", "finalize"), k_range = 2:10, models = c(1L,
    2L, 3L, 6L), final_k = NULL, final_model = NULL, ZScoreType = NULL, Scaling = NULL, ClusterVariableName = "Cluster",
    seed = 23492L, stability_resamples = 0L, stability_progress = FALSE, stability_cores = NULL,
    k = NULL, model = NULL, boundary_margin_threshold = .2, boundary_entropy_threshold = .6, crossfit_folds = 5L)
.ClusterRunModel(match.call(expand.dots = FALSE), .CreateClusterModel_MClust, environment())

.CreateClusterModel_MClust <- function(data, variables = NULL,
    method = c("exploratory", "finalize"), k_range = 2:10,
    models = c(1L, 2L, 3L, 6L), final_k = NULL, final_model = NULL,
    ZScoreType = NULL, Scaling = NULL,
    ClusterVariableName = "Cluster", seed = 23492L, stability_resamples = 0L,
    seed_stability = seed + 1L, stability_progress = FALSE,
    stability_cores = NULL
) {

  supplied <- list(k_range = !missing(k_range), models = !missing(models),
    final_k = !missing(final_k), final_model = !missing(final_model))
  if (!requireNamespace("mclust", quietly = TRUE)) stop("Package 'mclust' is required.")
  if (!requireNamespace("tidyLPA", quietly = TRUE)) stop("Package 'tidyLPA' is required.")
  stability_resamples <- .ValidateClusterStability(
    stability_resamples, seed_stability, stability_progress, stability_cores)
  method <- .ClusterMethod(method)
  .ValidateClusterLifecycle(method, supplied[c("k_range", "models")],
    supplied[c("final_k", "final_model")])
  Scaling <- .ResolveNumericClusterScaling(ZScoreType, Scaling)
  models <- .ResolveMclustModels(models)
  prep <- .PrepareClusterNumeric(data, variables, Scaling)
  if (!any(prep$complete_rows)) stop("No complete rows available for clustering.")
  X <- prep$X[prep$complete_rows, , drop = FALSE]
  if (method == "finalize") {
    if (is.null(final_k) || is.null(final_model)) stop("final_k and final_model are required for method = 'finalize'.")
    final_model <- .ResolveMclustModels(final_model, "final_model")
    k_range <- final_k; models <- final_model
  }
  set.seed(seed)
  candidates <- unlist(lapply(models, function(m) lapply(k_range, function(k) .MclustCandidate(X, k, m))), recursive = FALSE)
  good <- Filter(function(x) !is.null(x$fit), candidates)
  if (!length(good)) stop("No Mclust candidate could be estimated.")
  fit_table <- dplyr::bind_rows(lapply(good, `[[`, "row")) %>% dplyr::arrange(dplyr::desc(.data$BIC))
  Stability <- NULL
  if (stability_resamples > 0L) {
    stabilities <- lapply(seq_along(good), function(i) {
      candidate <- good[[i]]; k <- candidate$row$Classes[[1]]; model <- candidate$row$Model[[1]]
      reference <- rep(NA_integer_, nrow(prep$data)); reference[prep$complete_rows] <- candidate$fit$classification
      .ClusterSubsampleStability(prep$data, reference, function(boot, model_seed) {
        fitted <- .CreateClusterModel_MClust(boot, prep$variables, method = "finalize",
          final_k = k, final_model = model, ZScoreType = Scaling, seed = model_seed,
          stability_resamples = 0L)
        dplyr::select(
          fitted$DataWithClusters, dplyr::all_of(c(".row_id", "Cluster")))
      }, stability_resamples, seed_stability + i, list(Model = model, Classes = k),
      progress = stability_progress, stability_cores = stability_cores,
      memory_method = "mclust", memory_variables = prep$variables)
    })
    stability_summary <- dplyr::bind_rows(lapply(stabilities, `[[`, "summary"))
    fit_table <- dplyr::left_join(fit_table, stability_summary, by = c("Model", "Classes"))
    Stability <- .CombineClusterStabilities(stabilities, stability_resamples, seed_stability)
  }
  review <- .ClusterAHP(fit_table, higher = c("Entropy", "MinClusterN", "SizeBalance", "ReproducibilityScore"), lower = c("BIC", "ICL", "MaxUncertainty"), setting = "Gaussian-mixture model")
  fit_table <- review$fit_table
  recommended <- review$AHP$ahp_best_row
  best_i <- if (nrow(recommended)) which(vapply(good, function(x)
    identical(as.character(x$row$Model[[1]]), as.character(recommended$Model[[1]])) &&
      x$row$Classes[[1]] == recommended$Classes[[1]], logical(1)))[1] else
    which.max(vapply(good, function(x) x$row$BIC, numeric(1)))
  selected <- good[[best_i]]
  best <- selected$fit
  probs <- best$z
  individual <- dplyr::tibble(
    MembershipProbability = rep(NA_real_, nrow(prep$data)),
    Uncertainty = rep(NA_real_, nrow(prep$data)),
    MahalanobisDistance = rep(NA_real_, nrow(prep$data))
  )
  individual$MembershipProbability[prep$complete_rows] <- apply(probs, 1, max)
  individual$Uncertainty[prep$complete_rows] <- best$uncertainty
  individual$MahalanobisDistance[prep$complete_rows] <-
    .MclustDistanceToComponent(X, best, best$classification)
  for (i in seq_len(ncol(probs))) {
    individual[[paste0("Prob_", i)]] <- NA_real_
    individual[[paste0("Prob_", i)]][prep$complete_rows] <- probs[, i]
  }
  review_space <- .ClusterReviewSpace(X)
  centers <- if (is.null(dim(best$parameters$mean))) {
    matrix(best$parameters$mean, ncol = 1L)
  } else {
    t(best$parameters$mean)
  }
  colnames(centers) <- prep$variables
  variable_labels <- vapply(
    prep$variables, function(v) .ClusterVariableLabel(prep$data, v), character(1))
  ModelInfo <- list(
    mclust_model = best, fit_table = fit_table, AHP = review$AHP,
    ReviewSpace = review_space, centers = centers,
    final_k = best$G, final_model = selected$row$Model[[1]],
    final_model_name = selected$row$ModelName[[1]])
  base <- .ClusterOutput(prep, best$classification, ClusterVariableName, individual,
    ModelInfo = ModelInfo, Stability = Stability)
  individual <- base$DataWithClusters
  centre_scale <- .ClusterCentreScaleLabel(Scaling)
  ModelInfo$FitDiagnostics <- .ClusterFitDiagnostics(
    individual, "MahalanobisDistance", "Distance to component centre")
  ModelInfo$plots <- .DropNullPlots(list(
    bic = .ClusterCandidateCurve(fit_table, "BIC", "Bayesian information criterion"),
    icl = .ClusterCandidateCurve(fit_table, "ICL", "Integrated complete-data likelihood"),
    entropy = .ClusterCandidateCurve(fit_table, "Entropy", "Classification entropy"),
    centre_heatmap = PlotGroupHeatmap(
      centers, variable_labels, "Component mean profiles", centre_scale, group_label = "Cluster"),
    centre_profile = PlotGroupProfiles(
      centers, variable_labels, "Component mean profiles", centre_scale, group_label = "Cluster"),
    profiles = PlotGroupBoxplot(
      dplyr::mutate(base$DataWithClusters, dplyr::across(dplyr::all_of(ClusterVariableName), factor)), ClusterVariableName, prep$variables)))
  base$ModelInfo <- ModelInfo
  base$ModelFit <- .ClusterModelFit(
    individual, "MembershipProbability", "Posterior probability for the assigned class")
  if (!is.null(Stability)) Stability$plots <- .ClusterStabilityPlots(Stability)
  out <- c(list(method = method, vars_used = prep$variables, ClusterVariableName = ClusterVariableName,
                Preprocessing = list(ZScoreType = Scaling, Scaling = Scaling, ZScoreObject = prep$ZScoreObject),
                fit_plot = Cluster_PlotFitReview(fit_table)), base)
  out$Stability <- Stability
  out$ModelInfo_MClust <- out$ModelInfo
  out$Specification <- .ClusterSpecification(
    "Mclust", prep$variables, list(seed = seed, seed_stability = seed_stability),
    out$Preprocessing, dplyr::select(fit_table, dplyr::any_of(c("Model", "Classes"))),
    list(k = best$G, model = ModelInfo$final_model,
      model_name = ModelInfo$final_model_name), prep$complete_rows,
    list(distance_metric = "assigned-component Mahalanobis distance"))
  out$Specification$stability <- if (is.null(Stability)) NULL else Stability$settings
  class(out) <- c("Pipeline_MClust", class(out)); out
}

.ClusterCentreScaleLabel <- function(Scaling) {
  if (identical(Scaling, "Center and Scale") || identical(Scaling, "PreZScored")) {
    "Standard deviations"
  } else if (identical(Scaling, "Center Only")) {
    "Deviation from mean"
  } else "Centre"
}

.DropNullPlots <- function(plots) plots[!vapply(plots, is.null, logical(1))]

# Distance from each case to the centre of its assigned mixture component, in
# that component's own covariance metric. This is the mixture-model analogue of
# the SOM distance-to-best-matching-unit and gives projections a frozen cutoff.
.MclustDistanceToComponent <- function(X, fit, classification) {
  means <- fit$parameters$mean
  variance <- fit$parameters$variance
  vapply(seq_len(nrow(X)), function(i) {
    component <- classification[[i]]
    centre <- if (is.null(dim(means))) means[[component]] else means[, component]
    delta <- as.numeric(X[i, ]) - centre
    sigma <- tryCatch({
      if (!is.null(variance$sigma)) variance$sigma[, , component] else
        diag(
          if (!is.null(variance$sigmasq)) variance$sigmasq[[component]] else
            variance$scale,
          nrow = length(delta)
        )
    }, error = function(e) NULL)
    if (is.null(sigma)) return(sqrt(sum(delta^2)))
    solved <- tryCatch(solve(sigma, delta), error = function(e) NULL)
    if (is.null(solved)) sqrt(sum(delta^2)) else sqrt(max(0, sum(delta * solved)))
  }, numeric(1))
}

.MclustUncertaintyMap <- function(review_space, X, classification, uncertainty) {
  coordinates <- .ClusterReviewCoordinates(review_space, X)
  if (is.null(coordinates)) return(NULL)
  coordinates$Cluster <- .ClusterFactor(classification, NULL)
  coordinates$Uncertainty <- uncertainty
  axis_labels <- .ClusterReviewAxisLabels(review_space)
  ggplot2::ggplot(
    coordinates,
    ggplot2::aes(
      x = .data$ReviewDimension1, y = .data$ReviewDimension2,
      color = .data$Cluster, size = .data$Uncertainty)) +
    ggplot2::geom_point(alpha = 0.7) +
    ggplot2::scale_size_continuous(range = c(0.5, 4)) +
    .ClusterColourScale(coordinates$Cluster) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Classification uncertainty",

      x = axis_labels[[1]], y = axis_labels[[2]],
      color = "Cluster", size = "Uncertainty")
}

#' Project data onto a Mclust cluster model
#' @param object A `CreateClusterModel_MClust()` result.
#' @param data New observations.
#' @param ClusterVariableName Optional output cluster column name.
#' @return A full-length projection object. `DataWithClusters` holds posterior
#'   membership, uncertainty, and distance to the assigned component;
#'   `ProjectionFit` triages every projected case against the frozen training
#'   distance reference and holds the projected distance histogram, the
#'   fit-class summaries and method-specific projection diagnostics;
#'   `ModelFit$plots` holds posterior-confidence figures.
#' @noRd
#' @export
Cluster_Project.Pipeline_MClust <- function (object, data, ClusterVariableName = object$ClusterVariableName, seed = 23492L, unusual_alpha = 0.01, outlier_alpha = 0.001, missing_variables = NULL, mask_recovery_threshold = 0.8, vars_cluster = NULL, min_observed = 0.5, ...) {
  .ProjectClusterNoExtraArgs(...)
  .ClusterRunProjection(match.call(expand.dots = FALSE), .ProjectCluster.Pipeline_MClust, environment())
}

.ProjectCluster.Pipeline_MClust <- function(object, data, ClusterVariableName = object$ClusterVariableName, ...) {

  prep <- .ProjectClusterNumeric(object, data)
  ind <- dplyr::tibble(
    MembershipProbability = rep(NA_real_, nrow(prep$data)),
    Uncertainty = rep(NA_real_, nrow(prep$data)),
    MahalanobisDistance = rep(NA_real_, nrow(prep$data)))
  cl <- rep(NA_integer_, nrow(prep$data))
  X <- prep$X[prep$complete_rows, , drop = FALSE]
  if (any(prep$complete_rows)) {
    prediction <- stats::predict(object$ModelInfo$mclust_model, newdata = X)
    cl[prep$complete_rows] <- prediction$classification
    ind$MembershipProbability[prep$complete_rows] <- apply(prediction$z, 1, max)
    ind$Uncertainty[prep$complete_rows] <- if (is.null(prediction$uncertainty)) 1 - apply(prediction$z, 1, max) else prediction$uncertainty
    ind$MahalanobisDistance[prep$complete_rows] <- .MclustDistanceToComponent(
      X, object$ModelInfo$mclust_model, prediction$classification)
    for (i in seq_len(ncol(prediction$z))) { ind[[paste0("Prob_", i)]] <- NA_real_; ind[[paste0("Prob_", i)]][prep$complete_rows] <- prediction$z[, i] }
  }
  base <- .ClusterOutput(
    prep, cl[prep$complete_rows], ClusterVariableName, ind, object$ModelInfo)
  individual <- base$DataWithClusters
  ProjectionFit <- .ClusterProjectionFit(
    individual, object$ModelInfo$FitDiagnostics$distance_reference,
    "MahalanobisDistance", "Distance to component centre",
    confidence_var = "MembershipProbability",
    training_cluster = object$DataWithClusters$Cluster)
  ProjectionFit$plots$separation_map <- .ClusterSeparationMap(
    object$ModelInfo$ReviewSpace, X, cl[prep$complete_rows],
    object$ModelInfo$centers, prefix = "Projected")
  out <- c(list(vars_used = object$vars_used, ClusterVariableName = ClusterVariableName,
                Preprocessing = object$Specification$preprocessing), base)
  out$ModelFit <- .ClusterModelFit(
    individual, "MembershipProbability", "Posterior probability for the assigned class",
    threshold = 0.8, prefix = "Projected")
  out$ProjectionFit <- ProjectionFit
  class(out) <- c("Project_Mclust", class(out)); out
}

#' Fit a projectable K-means clustering model
#'
#' @description Use K-means to group participants with similar measurements around a cluster mean.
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
#' Compare silhouette widths and cluster sizes. Check whether the group means differ
#'   on several measurements or just one. Use `stability_resamples` to assess how often
#'   the groups recur in subsamples.
#'
#' @section Assigning new participants:
#' Pass the fitted model and the new data to [Cluster_Project()]. Assign each
#'   participant to the closest fitted cluster mean.
#'
#' @section Limitations:
#' Outliers can shift the means. Long, narrow clusters may split across several
#'   groups.
#'
#' @references
#' `stats::kmeans()` assigns observations to clusters. Silhouette widths use
#' `cluster::silhouette()`.
#'
#' R Core Team (2026). R: A Language and Environment for Statistical
#' Computing. R Foundation for Statistical Computing, Vienna, Austria.
#'
#' Maechler M, Rousseeuw P, Struyf A, Hubert M, Hornik K (2026). cluster:
#' Cluster Analysis Basics and Extensions. R package version 2.1.8.2.
#' \doi{10.32614/CRAN.package.cluster}
#'
#' MacQueen JB. Some methods for classification and analysis of
#' multivariate observations. In: *Proceedings of the Fifth Berkeley Symposium*; 1967.
#'
#' @inheritParams CreateClusterModel_MClust
#' @param final_k Number of clusters for a finalized K-means solution.
#' @param nstart Number of random K-means starts.
#' @inheritSection cluster-stability-output Stability output
#' @return A fitted model with `ModelInfo$fit_table` (WSS, between-cluster
#'   sum of squares, silhouette, Calinski-Harabasz index, and minimum cluster
#'   size) and subsample stability. WSS is lower-is-better; between-cluster
#'   sum of squares, silhouette, and Calinski-Harabasz are higher-is-better.
#'   Figures sit beside what they describe:
#'   `fit_plot` reviews candidates; `ModelInfo$plots` holds `elbow`,
#'   `silhouette` (the per-participant silhouette profile of the selected
#'   solution), `silhouette_by_k`, `calinski_harabasz`, `centre_heatmap`,
#'   `centre_profile`, and `profiles`;
#'   `ModelInfo$FitDiagnostics$plots` holds the distance-to-centroid
#'   histogram;
#'   `ModelFit$plots` holds assignment-margin figures; and `Stability$plots`
#'   holds cluster-recovery and complementary stability diagnostics.
#'   `ModelInfo$ReviewSpace` freezes the two-dimensional review space shared by
#'   the training and projection maps; it is diagnostic only and does not
#'   affect clustering.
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
CreateClusterModel_KMeans <- function (data, variables = NULL, method = c("exploratory", "finalize"), k_range = 2:10, final_k = NULL,
    ZScoreType = NULL, Scaling = NULL, ClusterVariableName = "Cluster", seed = 23492L, nstart = 50L,
    stability_resamples = 0L, stability_progress = FALSE, stability_cores = NULL,
    k = NULL, crossfit_folds = 5L)
.ClusterRunModel(match.call(expand.dots = FALSE), .CreateClusterModel_KMeans, environment())

.CreateClusterModel_KMeans <- function(data, variables = NULL,
    method = c("exploratory", "finalize"), k_range = 2:10, final_k = NULL,
    ZScoreType = NULL, Scaling = NULL,
    ClusterVariableName = "Cluster", seed = 23492L, nstart = 50L,
    stability_resamples = 0L, seed_stability = seed + 1L,
    stability_progress = FALSE, stability_cores = NULL
) {

  supplied <- list(k_range = !missing(k_range), final_k = !missing(final_k))
  stability_resamples <- .ValidateClusterStability(
    stability_resamples, seed_stability, stability_progress, stability_cores)
  method <- .ClusterMethod(method)
  .ValidateClusterLifecycle(method, supplied["k_range"], supplied["final_k"])
  Scaling <- .ResolveNumericClusterScaling(ZScoreType, Scaling)
  prep <- .PrepareClusterNumeric(data, variables, Scaling)
  X <- prep$X[prep$complete_rows, , drop = FALSE]; if (!nrow(X)) stop("No complete rows available for clustering.")
  ks <- if (method == "finalize") { if (is.null(final_k)) stop("final_k is required for method = 'finalize'."); final_k } else k_range
  fits <- lapply(ks, function(k) { set.seed(seed + k); stats::kmeans(X, centers = k, nstart = nstart) })
  rows <- dplyr::bind_rows(lapply(seq_along(fits), function(i) {
    fit <- fits[[i]]; sil <- NA_real_
    if (requireNamespace("cluster", quietly = TRUE) && nrow(fit$centers) > 1 && nrow(X) > 2) sil <- mean(cluster::silhouette(fit$cluster, dist(X))[, "sil_width"])
    ch <- if (fit$tot.withinss > 0 && length(fit$size) > 1) {
      (fit$betweenss / (length(fit$size) - 1)) / (fit$tot.withinss / (nrow(X) - length(fit$size)))
    } else NA_real_
    dplyr::tibble(Classes = ks[[i]], WSS = fit$tot.withinss,
      BetweenSS = fit$betweenss, CalinskiHarabasz = ch,
      Silhouette = sil, MinClusterN = min(fit$size),
      SizeBalance = min(fit$size) / max(fit$size))
  }))
  Stability <- NULL
  if (stability_resamples > 0L) {
    stabilities <- lapply(seq_along(ks), function(i) {
      k <- ks[[i]]; reference <- rep(NA_integer_, nrow(prep$data)); reference[prep$complete_rows] <- fits[[i]]$cluster
      .ClusterSubsampleStability(prep$data, reference, function(boot, model_seed) {
        fitted <- .CreateClusterModel_KMeans(boot, prep$variables, method = "finalize",
          final_k = k, ZScoreType = Scaling, seed = model_seed, nstart = nstart,
          stability_resamples = 0L)
        dplyr::select(
          fitted$DataWithClusters, dplyr::all_of(c(".row_id", "Cluster")))
      }, stability_resamples, seed_stability + k, list(Classes = k),
      progress = stability_progress, stability_cores = stability_cores,
      memory_method = "kmeans", memory_variables = prep$variables)
    })
    stability_summary <- dplyr::bind_rows(lapply(stabilities, `[[`, "summary"))
    rows <- dplyr::left_join(rows, stability_summary, by = "Classes")
    Stability <- .CombineClusterStabilities(stabilities, stability_resamples, seed_stability)
  }
  review <- .ClusterAHP(rows, higher = c("Silhouette", "CalinskiHarabasz", "MinClusterN", "SizeBalance", "ReproducibilityScore"), lower = "WSS", setting = "K-means k")
  rows <- review$fit_table
  best_i <- if (any(rows$Recommended)) which(rows$Recommended)[1] else if (all(is.na(rows$Silhouette))) which.min(rows$WSS) else which.max(rows$Silhouette)
  best <- fits[[best_i]]
  ind <- dplyr::tibble(DistanceToCentroid = rep(NA_real_, nrow(prep$data)), AssignmentMargin = rep(NA_real_, nrow(prep$data)))
  d <- as.matrix(stats::dist(rbind(best$centers, X)))[seq_len(nrow(best$centers)), nrow(best$centers) + seq_len(nrow(X)), drop = FALSE]
  dd <- t(d); ind$DistanceToCentroid[prep$complete_rows] <- apply(dd, 1, min)
  ind$AssignmentMargin[prep$complete_rows] <- apply(dd, 1, function(x) diff(sort(x))[1])
  silhouette_object <- NULL
  if (requireNamespace("cluster", quietly = TRUE) &&
      nrow(best$centers) > 1L && nrow(X) > 2L) {
    silhouette_object <- tryCatch(
      cluster::silhouette(best$cluster, stats::dist(X)), error = function(e) NULL)
  }
  review_space <- .ClusterReviewSpace(X)
  variable_labels <- vapply(
    prep$variables, function(v) .ClusterVariableLabel(prep$data, v), character(1))
  ModelInfo <- list(
    kmeans_model = best, fit_table = rows, AHP = review$AHP,
    ReviewSpace = review_space, centers = best$centers,
    silhouette = silhouette_object, final_k = nrow(best$centers))
  base <- .ClusterOutput(prep, best$cluster, ClusterVariableName, ind,
    ModelInfo, Stability = Stability)
  individual <- base$DataWithClusters
  centre_scale <- .ClusterCentreScaleLabel(Scaling)
  ModelInfo$FitDiagnostics <- .ClusterFitDiagnostics(
    individual, "DistanceToCentroid", "Distance to assigned centroid")
  ModelInfo$plots <- .DropNullPlots(list(
    elbow = .ClusterCandidateCurve(
      rows, "WSS", "Within-cluster sum of squares by k",
      "Within-cluster sum of squares"),
    silhouette = Cluster_PlotSilhouette(
      silhouette_object,
      paste0("Silhouette profile (k = ", nrow(best$centers), ")")),
    silhouette_by_k = .ClusterCandidateCurve(
      rows, "Silhouette", "Average silhouette width by k",
      "Average silhouette width"),
    calinski_harabasz = .ClusterCandidateCurve(
      rows, "CalinskiHarabasz", "Calinski-Harabasz index by k"),
    centre_heatmap = PlotGroupHeatmap(
      best$centers, variable_labels, "Cluster centroid profiles", centre_scale, group_label = "Cluster"),
    centre_profile = PlotGroupProfiles(
      best$centers, variable_labels, "Cluster centroid profiles", centre_scale, group_label = "Cluster"),
    profiles = PlotGroupBoxplot(
      dplyr::mutate(base$DataWithClusters, dplyr::across(dplyr::all_of(ClusterVariableName), factor)), ClusterVariableName, prep$variables)))
  base$ModelInfo <- ModelInfo
  base$ModelFit <- .ClusterModelFit(
    individual, "AssignmentMargin",
    "Distance margin to the second-nearest centroid", bounded = FALSE)
  if (!is.null(Stability)) Stability$plots <- .ClusterStabilityPlots(Stability)
  out <- c(list(method = method, vars_used = prep$variables, ClusterVariableName = ClusterVariableName,
                Preprocessing = list(ZScoreType = Scaling, Scaling = Scaling, ZScoreObject = prep$ZScoreObject),
                fit_plot = Cluster_PlotFitReview(rows)), base)
  out$Stability <- Stability
  out$ModelInfo_KMeans <- out$ModelInfo
  out$Specification <- .ClusterSpecification(
    "KMeans", prep$variables, list(seed = seed, seed_stability = seed_stability),
    out$Preprocessing, dplyr::select(rows, dplyr::any_of("Classes")),
    list(k = nrow(best$centers)), prep$complete_rows,
    list(distance_metric = "Euclidean distance to frozen centroid"))
  out$Specification$stability <- if (is.null(Stability)) NULL else Stability$settings
  class(out) <- c("Pipeline_KMeans", class(out)); out
}

#' Project data onto a K-means cluster model
#' @inheritParams Cluster_Project
#' @return A full-length projection object with nearest-centroid assignments,
#'   distances, and assignment margins. `ProjectionFit` triages every projected
#'   case against the frozen training distance reference and holds the projected
#'   distance histogram, the frozen-centroid `separation_map`, the
#'   fit-class summaries and method-specific projection diagnostics.
#' @noRd
#' @export
Cluster_Project.Pipeline_KMeans <- function (object, data, ClusterVariableName = object$ClusterVariableName, seed = 23492L, unusual_alpha = 0.01, outlier_alpha = 0.001, missing_variables = NULL, mask_recovery_threshold = 0.8, vars_cluster = NULL, min_observed = 0.5, ...) {
  .ProjectClusterNoExtraArgs(...)
  .ClusterRunProjection(match.call(expand.dots = FALSE), .ProjectCluster.Pipeline_KMeans, environment())
}

.ProjectCluster.Pipeline_KMeans <- function(object, data, ClusterVariableName = object$ClusterVariableName, ...) {

  prep <- .ProjectClusterNumeric(object, data); cl <- rep(NA_integer_, nrow(prep$data)); ind <- dplyr::tibble(DistanceToCentroid = rep(NA_real_, nrow(prep$data)), AssignmentMargin = rep(NA_real_, nrow(prep$data)))
  X <- prep$X[prep$complete_rows, , drop = FALSE]
  centers <- object$ModelInfo$kmeans_model$centers
  if (any(prep$complete_rows)) {
    ds <- sapply(seq_len(nrow(centers)), function(i) rowSums((sweep(X, 2, centers[i, ], "-"))^2))
    if (is.null(dim(ds))) ds <- matrix(ds, ncol = 1)
    cl[prep$complete_rows] <- max.col(-ds)
    ind$DistanceToCentroid[prep$complete_rows] <- sqrt(apply(ds, 1, min))
    ind$AssignmentMargin[prep$complete_rows] <- apply(
      ds, 1, function(x) diff(sqrt(sort(x)))[1])
  }
  base <- .ClusterOutput(
    prep, cl[prep$complete_rows], ClusterVariableName, ind, object$ModelInfo)
  individual <- base$DataWithClusters
  ProjectionFit <- .ClusterProjectionFit(
    individual, object$ModelInfo$FitDiagnostics$distance_reference,
    "DistanceToCentroid", "Distance to assigned centroid",
    training_cluster = object$DataWithClusters$Cluster)
  ProjectionFit$plots$separation_map <- .ClusterSeparationMap(
    object$ModelInfo$ReviewSpace, X, cl[prep$complete_rows], centers,
    prefix = "Projected")
  out <- c(list(vars_used = object$vars_used, ClusterVariableName = ClusterVariableName, Preprocessing = object$Specification$preprocessing), base)
  out$ModelFit <- .ClusterModelFit(
    individual, "AssignmentMargin",
    "Distance margin to the second-nearest centroid", prefix = "Projected",
    bounded = FALSE)
  out$ProjectionFit <- ProjectionFit
  class(out) <- c("Project_KMeans", class(out)); out
}

.CreatePCACluster <- function(data, variables, algorithm, method, k_range,
    final_k, final_model, Scaling, ClusterVariableName, seed, pca_variance_threshold,
    nstart = NULL, models = c(1L, 2L, 3L, 6L),
    stability_resamples = 0L, seed_stability = seed + 1L,
    stability_progress = FALSE, stability_cores = NULL, components = NULL) {
  stability_resamples <- .ValidateClusterStability(
    stability_resamples, seed_stability, stability_progress, stability_cores)
  prep <- .PrepareClusterNumeric(data, variables, Scaling)
  if (!any(prep$complete_rows)) stop("No complete rows available for PCA clustering.")
  df_PCA <- as.data.frame(prep$X[prep$complete_rows, , drop = FALSE])
  pca <- PCA_CreateObject(
    data = df_PCA, variables = colnames(df_PCA), backend = "psych",
    center = FALSE, scale = FALSE, variance_threshold = pca_variance_threshold,
    n_components = components, MissingDataStrategy = "complete_cases", Relabel = FALSE)
  df_Scores <- as.data.frame(pca$Scores)
  score_vars <- names(df_Scores)

  FitScoreModel <- function(fit_method, candidate_k = final_k,
      candidate_model = final_model) {
    if (algorithm == "mclust") {
      if (identical(fit_method, "finalize")) {
        .CreateClusterModel_MClust(
          df_Scores, score_vars, method = "finalize", final_k = candidate_k,
          final_model = candidate_model, ZScoreType = "None",
          ClusterVariableName = ClusterVariableName, seed = seed, stability_resamples = 0L)
      } else {
        .CreateClusterModel_MClust(
          df_Scores, score_vars, method = "exploratory", k_range = k_range,
          models = models, ZScoreType = "None", ClusterVariableName = ClusterVariableName,
          seed = seed, stability_resamples = 0L)
      }
    } else {
      if (identical(fit_method, "finalize")) {
        .CreateClusterModel_KMeans(
          df_Scores, score_vars, method = "finalize", final_k = candidate_k,
          ZScoreType = "None", ClusterVariableName = ClusterVariableName,
          seed = seed, nstart = nstart, stability_resamples = 0L)
      } else {
        .CreateClusterModel_KMeans(
          df_Scores, score_vars, method = "exploratory", k_range = k_range,
          ZScoreType = "None", ClusterVariableName = ClusterVariableName,
          seed = seed, nstart = nstart, stability_resamples = 0L)
      }
    }
  }

  review_model <- FitScoreModel(method)
  fit_table <- review_model$ModelInfo$fit_table
  Stability <- NULL
  if (stability_resamples > 0L) {
    candidate_rows <- if (algorithm == "mclust") {
      dplyr::distinct(fit_table, .data$Model, .data$Classes)
    } else dplyr::distinct(fit_table, .data$Classes)
    stabilities <- lapply(seq_len(nrow(candidate_rows)), function(i) {
      candidate_k <- candidate_rows$Classes[[i]]
      candidate_model <- if (algorithm == "mclust") candidate_rows$Model[[i]] else NULL
      reference_fit <- .CreatePCACluster(
        data, prep$variables, algorithm, "finalize", candidate_k,
        candidate_k, candidate_model, Scaling, ClusterVariableName, seed,
        pca_variance_threshold, nstart, models, 0L, seed_stability, FALSE)
      reference <- reference_fit$DataWithClusters$Cluster
      .ClusterSubsampleStability(data, reference, function(boot, model_seed) {
        fitted <- .CreatePCACluster(
          boot, prep$variables, algorithm, "finalize", candidate_k,
          candidate_k, candidate_model, Scaling, ClusterVariableName, model_seed,
          pca_variance_threshold, nstart, models, 0L,
          seed_stability, FALSE)
        dplyr::select(
          fitted$DataWithClusters, dplyr::all_of(c(".row_id", "Cluster")))
      }, stability_resamples, seed_stability + i,
      candidate = if (algorithm == "mclust") {
        list(Model = candidate_model, Classes = candidate_k)
      } else list(Classes = candidate_k), progress = stability_progress,
      stability_cores = stability_cores,
      memory_method = if (algorithm == "mclust") "mca_mclust" else "pca",
      memory_variables = prep$variables)
    })
    Stability <- .CombineClusterStabilities(
      stabilities, stability_resamples, seed_stability)
    join_by <- if (algorithm == "mclust") c("Model", "Classes") else "Classes"
    fit_table <- dplyr::left_join(fit_table, Stability$summary, by = join_by)
  }

  review <- if (algorithm == "mclust") {
    .ClusterAHP(fit_table,
      higher = c("Entropy", "MinClusterN", "SizeBalance", "ReproducibilityScore"),
      lower = c("BIC", "ICL", "MaxUncertainty"), setting = "PCA plus Gaussian-mixture model")
  } else {
    .ClusterAHP(fit_table,
      higher = c("Silhouette", "CalinskiHarabasz", "MinClusterN", "SizeBalance", "ReproducibilityScore"),
      lower = "WSS", setting = "PCA plus K-means k")
  }
  recommended <- review$AHP$ahp_best_row
  selected_k <- recommended$Classes[[1]]
  selected_model <- if (algorithm == "mclust") recommended$Model[[1]] else NULL
  selected <- FitScoreModel("finalize", selected_k, selected_model)
  selected$method <- method
  selected$ModelInfo$fit_table <- review$fit_table
  selected$ModelInfo$AHP <- review$AHP
  selected$Stability <- Stability

  reduced_individual <- selected$DataWithClusters
  indicator_names <- setdiff(names(reduced_individual), "Cluster")
  individual <- as.data.frame(lapply(reduced_individual[indicator_names], function(x) {
    if (is.logical(x)) rep(NA, nrow(prep$data)) else if (is.character(x)) {
      rep(NA_character_, nrow(prep$data))
    } else rep(NA_real_, nrow(prep$data))
  }))
  individual[prep$complete_rows, indicator_names] <- reduced_individual[indicator_names]
  base <- .ClusterOutput(
    prep, reduced_individual$Cluster, ClusterVariableName, individual,
    selected$ModelInfo, Stability = Stability)
  individual <- base$DataWithClusters

  # The inner model already built its structure figures in PCA score space,
  # which is where this pipeline actually clusters. Add the reduction layer's
  # own figures and restate the profiles in the original measurement scale,
  # because that is what a reader has to interpret clinically.
  ModelInfo <- selected$ModelInfo
  distance_var <- if (algorithm == "mclust") "MahalanobisDistance" else
    "DistanceToCentroid"
  distance_label <- if (algorithm == "mclust") "Distance to component centre" else
    "Distance to assigned centroid"
  ModelInfo$FitDiagnostics <- .ClusterFitDiagnostics(
    individual, distance_var, distance_label)
  score_plots <- selected$ModelInfo$plots[
    !names(selected$ModelInfo$plots) %in% "profiles"]
  ModelInfo$plots <- .DropNullPlots(c(
    list(scree = pca$p_scree, loadings = pca$Lollipop),
    score_plots,
    list(
      profiles = PlotGroupBoxplot(
        dplyr::mutate(base$DataWithClusters, dplyr::across(dplyr::all_of(ClusterVariableName), factor)), ClusterVariableName, prep$variables))))
  ModelInfo$fit_table <- review$fit_table
  ModelInfo$AHP <- review$AHP
  base$ModelInfo <- ModelInfo
  base$ModelFit <- selected$ModelFit
  base$DataWithClusters <- individual
  if (!is.null(Stability)) Stability$plots <- .ClusterStabilityPlots(Stability)
  out <- c(list(
    method = method, vars_used = prep$variables, ClusterVariableName = ClusterVariableName,
    Preprocessing = list(
      ZScoreType = Scaling, Scaling = Scaling, ZScoreObject = prep$ZScoreObject, PCAObject = pca,
      PCVariables = score_vars), PCA = pca,
    fit_plot = Cluster_PlotFitReview(review$fit_table)), base)
  out$Stability <- Stability
  out[[if (algorithm == "mclust") "ModelInfo_MClust" else "ModelInfo_KMeans"]] <- out$ModelInfo
  out$ModelInfo_PCA <- list(PCAObject = pca, ZScoreType = Scaling, Scaling = Scaling,
    ZScoreObject = prep$ZScoreObject, PCVariables = score_vars)
  out$Specification <- .ClusterSpecification(
    if (algorithm == "mclust") "PCA + Mclust" else "PCA + KMeans",
    prep$variables, list(seed = seed, seed_stability = seed_stability),
    out$Preprocessing, review$fit_table, list(), prep$complete_rows)
  out$Specification$stability <- if (is.null(Stability)) NULL else Stability$settings
  class(out) <- c(
    if (algorithm == "mclust") "Pipeline_PCA_MClust" else "Pipeline_PCA_KMeans",
    class(selected))
  out
}

# Expand a reduced-space diagnostic table back to full length, preserving the
# type of each column so factors such as Projection_Fit_Class survive.
.PadIndividual <- function(reduced, indicator_names, n_rows, rows) {
  padded <- lapply(reduced[indicator_names], function(column) {
    filled <- if (is.factor(column)) {
      factor(rep(NA_character_, n_rows), levels = levels(column))
    } else if (is.logical(column)) {
      rep(NA, n_rows)
    } else if (is.character(column)) {
      rep(NA_character_, n_rows)
    } else rep(NA_real_, n_rows)
    filled[rows] <- column
    filled
  })
  dplyr::as_tibble(padded)
}

.ProjectPCACluster <- function(object, data, algorithm, ClusterVariableName) {
  prep <- .ProjectClusterNumeric(object, data)
  complete <- prep$complete_rows
  if (!any(complete)) {
    individual <- dplyr::tibble(Distance = rep(NA_real_, nrow(prep$data)))
    return(.ClusterOutput(
      prep, integer(), ClusterVariableName, individual, object$ModelInfo))
  }
  pca_projection <- PCA_Project(
    data = as.data.frame(prep$X[complete, , drop = FALSE]),
    PCAInput = object$Specification$preprocessing$PCAObject, InputType = "PCAObj",
    center = FALSE, scale = FALSE)
  base <- object
  base$vars_used <- object$Specification$preprocessing$PCVariables
  base$Specification$preprocessing <- list(ZScoreType = "None", Scaling = "None", ZScoreObject = NULL)
  class(base) <- if (algorithm == "mclust") "Pipeline_MClust" else "Pipeline_KMeans"
  projected_scores <- if (algorithm == "mclust") {
    .ProjectCluster.Pipeline_MClust(base, pca_projection$Scores, ClusterVariableName)
  } else .ProjectCluster.Pipeline_KMeans(base, pca_projection$Scores, ClusterVariableName)
  reduced <- projected_scores$DataWithClusters
  indicator_names <- setdiff(names(reduced), "Cluster")
  individual <- .PadIndividual(
    reduced, indicator_names, nrow(prep$data), complete)
  result <- .ClusterOutput(
    prep, reduced$Cluster, ClusterVariableName, individual, object$ModelInfo)
  individual <- result$DataWithClusters
  out <- c(list(
    vars_used = object$vars_used, ClusterVariableName = ClusterVariableName,
    Preprocessing = object$Specification$preprocessing), result)
  out$ModelFit <- projected_scores$ModelFit
  out$DataWithClusters <- individual
  ProjectionFit <- projected_scores$ProjectionFit
  ProjectionFit$individual <- individual
  out$ProjectionFit <- ProjectionFit
  class(out) <- c(
    if (algorithm == "mclust") "Project_PCAMclust" else "Project_PCAKMeans",
    class(out))
  out
}

#' Fit PCA followed by Mclust
#'
#' @description Use PCA to summarize correlated variables, then fit a Gaussian mixture model to
#'   the component scores.
#'
#' @section Data requirements:
#' Name ordered factors explicitly in `variables` to include them. The model uses
#' their level ranks and applies the same ranks to new participants.
#'
#' Use one row per participant and one numeric column per measurement. Standardize
#'   measurements recorded in different units.
#'
#' @section Choosing the number of clusters:
#' Use `method = "exploratory"` to compare cluster counts in `k_range` and covariance
#'   structures in `models`. Use `method = "finalize"` with `final_k` and `final_model`
#'   to fit the selected solution.
#'
#' @section Evaluating cluster quality:
#' Review the loadings and compare information criteria, group sizes and posterior
#'   probabilities across models. Use `stability_resamples` to assess how often the
#'   groups recur in subsamples.
#'
#' @section Assigning new participants:
#' Pass the fitted model and the new data to [Cluster_Project()]. Apply the training
#'   PCA, then calculate group membership probabilities from the fitted mixture.
#'
#' @section Limitations:
#' A component can explain little overall variance and still distinguish groups.
#'   Check how the result changes with the number retained.
#'
#' @references
#' `stats::prcomp()` calculates the component scores.
#' `tidyLPA::estimate_profiles()` fits the mixture models with `mclust`.
#'
#' R Core Team (2026). R: A Language and Environment for Statistical
#' Computing. R Foundation for Statistical Computing, Vienna, Austria.
#'
#' Rosenberg J, Beymer P, Anderson D, Van Lissa C, Schmidt J (2018).
#' tidyLPA: An R Package to Easily Carry Out Latent Profile Analysis (LPA)
#' Using Open-Source or Commercial Software. Journal of Open Source
#' Software, 3(30), 978. \doi{10.21105/joss.00978}
#'
#' Scrucca L, Fraley C, Murphy TB, Raftery AE (2023). Model-Based
#' Clustering, Classification, and Density Estimation Using mclust in R.
#' Chapman and Hall/CRC. ISBN 978-1032234953. \doi{10.1201/9781003277965}
#'
#' Jolliffe IT, Cadima J. Principal component analysis: a review
#' and recent developments. *Phil Trans R Soc A.* 2016;374:20150202.
#'
#' @inheritParams CreateClusterModel_MClust
#' @param variance_threshold Proportion of cumulative variance to retain when `n_components` is NULL.
#' @param pca_variance_threshold Deprecated. Use `variance_threshold`.
#' @inheritSection cluster-stability-output Stability output
#' @return A frozen PCA and Gaussian-mixture pipeline with full-pipeline
#'   subsample stability. `ModelInfo$plots` leads with the reduction layer's
#'   `scree` and `loadings`, followed by the mixture-model structure figures in
#'   score space and `profiles` restated in the original measurement scale.
#'   Candidate metrics and the advisory recommendation are in
#'   `ModelInfo$fit_table` and `ModelInfo$AHP`; BIC/ICL/AIC, entropy, and
#'   uncertainty use the same interpretation as Mclust.
#' @inheritSection cluster-native-output Native output scheme
#' @param k Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
#' @param model Selected covariance-model number for finalize; do not also supply final_model.
#' @param components Deprecated. Use `n_components`.
#' @param n_components Number of retained reduction components for finalize; NULL retains the variance-threshold rule.
#' @param boundary_margin_threshold Boundary diagnostic threshold: margin below this value (default 0.2). Defines boundary membership after the cross-fitted distance-fit priority.
#' @param boundary_entropy_threshold Boundary diagnostic threshold: normalized entropy above this value (default 0.6). Defines boundary membership after the cross-fitted distance-fit priority.
#' @export
#' @param crossfit_folds Balanced held-out novelty folds (default 5L). Only the
#'   selected returned model is calibrated; each fold refits the finalized
#'   specification and preprocessing without re-selection. Candidate, stability
#'   and benchmark refits do not recursively calibrate.
#' @seealso [Cluster_Project()],
#'   [Cluster_CompareModels()],
#'   [Cluster_CompareMethodStability()]
CreateClusterModel_PCA_MClust <- function (data, variables = NULL, method = c("exploratory", "finalize"), k_range = 2:10, models = c(1L,
    2L, 3L, 6L), final_k = NULL, final_model = NULL, ZScoreType = NULL, Scaling = NULL, ClusterVariableName = "Cluster",
    seed = 23492L, variance_threshold = 0.85, stability_resamples = 0L, stability_progress = FALSE,
    stability_cores = NULL,
    k = NULL, model = NULL, n_components = NULL, boundary_margin_threshold = .2, boundary_entropy_threshold = .6, crossfit_folds = 5L,
    components = lifecycle::deprecated(), pca_variance_threshold = lifecycle::deprecated())
.ClusterRunModel(match.call(expand.dots = FALSE), .CreateClusterModel_PCA_MClust, environment())

.CreateClusterModel_PCA_MClust <- function(data, variables = NULL, method = c("exploratory", "finalize"),
    k_range = 2:10, models = c(1L, 2L, 3L, 6L), final_k = NULL, final_model = NULL,
    ZScoreType = NULL, Scaling = NULL,
    ClusterVariableName = "Cluster", seed = 23492L, pca_variance_threshold = 0.85,
    stability_resamples = 0L, seed_stability = seed + 1L,
    stability_progress = FALSE, stability_cores = NULL, components = NULL
) {

  supplied <- list(k_range = !missing(k_range), models = !missing(models),
    final_k = !missing(final_k), final_model = !missing(final_model))
  method <- .ClusterMethod(method)
  .ValidateClusterLifecycle(method, supplied[c("k_range", "models")],
    supplied[c("final_k", "final_model")])
  resolved_scaling <- .ResolveNumericClusterScaling(ZScoreType, Scaling)
  .CreatePCACluster(data, variables, "mclust", method, k_range, final_k, final_model,
                    resolved_scaling, ClusterVariableName, seed, pca_variance_threshold, models = .ResolveMclustModels(models),
                    stability_resamples = stability_resamples, seed_stability = seed_stability,
                    stability_progress = stability_progress,
                    stability_cores = stability_cores, components = components)
}

#' Project data onto a PCA + Mclust model
#' @inheritParams Cluster_Project
#' @return A full-length projection through the frozen scaling, PCA, and
#'   Mclust layers, with posterior membership in `ModelFit` and the projection
#'   triage in `ProjectionFit`.
#' @noRd
#' @export
Cluster_Project.Pipeline_PCA_MClust <- function (object, data, ClusterVariableName = object$ClusterVariableName, seed = 23492L, unusual_alpha = 0.01, outlier_alpha = 0.001, missing_variables = NULL, mask_recovery_threshold = 0.8, vars_cluster = NULL, min_observed = 0.5, ...) {
  .ProjectClusterNoExtraArgs(...)
  .ClusterRunProjection(match.call(expand.dots = FALSE), .ProjectCluster.Pipeline_PCA_MClust, environment())
}

.ProjectCluster.Pipeline_PCA_MClust <- function(object, data, ClusterVariableName = object$ClusterVariableName, ...) {

  .ProjectPCACluster(object, data, "mclust", ClusterVariableName)
}

#' Fit PCA followed by K-means
#'
#' @description Use principal component analysis (PCA) to summarize correlated variables, then
#'   cluster participants by their component scores using K-means.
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
#' Review the PCA loadings, silhouette widths and cluster sizes. Repeat with a
#'   different number of components to assess sensitivity. Use `stability_resamples` to
#'   assess how often the groups recur in subsamples.
#'
#' @section Assigning new participants:
#' Pass the fitted model and the new data to [Cluster_Project()]. Calculate scores
#'   using the training PCA and assign each participant to the nearest cluster mean in
#'   that space.
#'
#' @section Limitations:
#' Differences on discarded components cannot separate the clusters.
#'
#' @references
#' The analysis uses `stats::prcomp()` and `stats::kmeans()`. Silhouette
#' widths use `cluster::silhouette()`.
#'
#' R Core Team (2026). R: A Language and Environment for Statistical
#' Computing. R Foundation for Statistical Computing, Vienna, Austria.
#'
#' Maechler M, Rousseeuw P, Struyf A, Hubert M, Hornik K (2026). cluster:
#' Cluster Analysis Basics and Extensions. R package version 2.1.8.2.
#' \doi{10.32614/CRAN.package.cluster}
#'
#' Jolliffe IT, Cadima J. *Phil Trans R Soc A.* 2016;374:20150202.
#'
#' @inheritParams CreateClusterModel_KMeans
#' @param final_k Number of clusters for a finalized PCA + K-means solution.
#' @param variance_threshold Proportion of cumulative variance to retain when `n_components` is NULL.
#' @param pca_variance_threshold Deprecated. Use `variance_threshold`.
#' @inheritSection cluster-stability-output Stability output
#' @return A frozen PCA and K-means pipeline with full-pipeline subsample
#'   stability. `ModelInfo$plots` leads with the reduction layer's `scree` and
#'   `loadings`, followed by the K-means structure figures in score space
#'   (including the per-participant `silhouette` profile) and `profiles`
#'   restated in the original measurement scale. WSS/BSS, silhouette, and
#'   Calinski-Harabasz use the same interpretation as K-means.
#' @inheritSection cluster-native-output Native output scheme
#' @param k Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
#' @param components Deprecated. Use `n_components`.
#' @param n_components Number of retained reduction components for finalize; NULL retains the variance-threshold rule.
#' @export
#' @param crossfit_folds Balanced held-out novelty folds (default 5L). Only the
#'   selected returned model is calibrated; each fold refits the finalized
#'   specification and preprocessing without re-selection. Candidate, stability
#'   and benchmark refits do not recursively calibrate.
#' @seealso [Cluster_Project()],
#'   [Cluster_CompareModels()],
#'   [Cluster_CompareMethodStability()]
CreateClusterModel_PCA_KMeans <- function (data, variables = NULL, method = c("exploratory", "finalize"), k_range = 2:10, final_k = NULL,
    ZScoreType = NULL, Scaling = NULL, ClusterVariableName = "Cluster", seed = 23492L, nstart = 50L,
    variance_threshold = 0.85, stability_resamples = 0L, stability_progress = FALSE, stability_cores = NULL,
    k = NULL, n_components = NULL, crossfit_folds = 5L,
    components = lifecycle::deprecated(), pca_variance_threshold = lifecycle::deprecated())
.ClusterRunModel(match.call(expand.dots = FALSE), .CreateClusterModel_PCA_KMeans, environment())

.CreateClusterModel_PCA_KMeans <- function(data, variables = NULL, method = c("exploratory", "finalize"),
    k_range = 2:10, final_k = NULL,
    ZScoreType = NULL, Scaling = NULL,
    ClusterVariableName = "Cluster", seed = 23492L, nstart = 50L, pca_variance_threshold = 0.85,
    stability_resamples = 0L, seed_stability = seed + 1L,
    stability_progress = FALSE, stability_cores = NULL, components = NULL
) {

  supplied <- list(k_range = !missing(k_range), final_k = !missing(final_k))
  method <- .ClusterMethod(method)
  .ValidateClusterLifecycle(method, supplied["k_range"], supplied["final_k"])
  resolved_scaling <- .ResolveNumericClusterScaling(ZScoreType, Scaling)
  .CreatePCACluster(data, variables, "kmeans", method, k_range, final_k, NULL,
                    resolved_scaling, ClusterVariableName, seed, pca_variance_threshold, nstart,
                    stability_resamples = stability_resamples, seed_stability = seed_stability,
                    stability_progress = stability_progress,
                    stability_cores = stability_cores, components = components)
}

#' Project data onto a PCA + K-means model
#' @inheritParams Cluster_Project
#' @return A full-length projection through frozen scaling, PCA, and centroid
#'   layers, with distances and margins in `ModelFit` and the projection triage
#'   in `ProjectionFit`.
#' @noRd
#' @export
Cluster_Project.Pipeline_PCA_KMeans <- function (object, data, ClusterVariableName = object$ClusterVariableName, seed = 23492L, unusual_alpha = 0.01, outlier_alpha = 0.001, missing_variables = NULL, mask_recovery_threshold = 0.8, vars_cluster = NULL, min_observed = 0.5, ...) {
  .ProjectClusterNoExtraArgs(...)
  .ClusterRunProjection(match.call(expand.dots = FALSE), .ProjectCluster.Pipeline_PCA_KMeans, environment())
}

.ProjectCluster.Pipeline_PCA_KMeans <- function(object, data, ClusterVariableName = object$ClusterVariableName, ...) {

  .ProjectPCACluster(object, data, "kmeans", ClusterVariableName)
}

# Distance from every training case to the nearest core point other than
# itself. This is the training-side counterpart of the nearest-core distance a
# projected case is scored on, so the two are on one scale and the frozen
# high-distance cutoff means the same thing in both.
.HDBSCANNearestCoreDistance <- function(X, core_clusters) {
  core_rows <- which(core_clusters > 0)
  if (!length(core_rows)) return(rep(NA_real_, nrow(X)))
  core_X <- X[core_rows, , drop = FALSE]
  if (nrow(core_X) < 2L) {
    distances <- sqrt(rowSums(sweep(X, 2, core_X[1, ], "-")^2))
    # The only core point has no other core point to be measured against.
    distances[core_rows] <- NA_real_
    return(distances)
  }
  neighbours <- dbscan::kNN(core_X, k = 2L, query = X)
  nearest_row <- core_rows[neighbours$id[, 1]]
  ifelse(nearest_row == seq_len(nrow(X)),
         neighbours$dist[, 2], neighbours$dist[, 1])
}

#' Fit a projectable HDBSCAN model
#'
#' @description Use HDBSCAN to identify dense groups of participants and flag observations outside
#'   those groups as noise.
#'
#' @section Data requirements:
#' Name ordered factors explicitly in `variables` to include them. The model uses
#' their level ranks and applies the same ranks to new participants.
#'
#' Use one row per participant and one numeric column per measurement. Standardize
#'   measurements recorded in different units.
#'
#' @section Choosing the number of clusters:
#' HDBSCAN determines the number of clusters. Use `method = "exploratory"` to compare
#'   `minPts_range` and `cluster_selection_epsilon_range`. With `method = "finalize"`,
#'   specify `final_minPts` and `final_cluster_selection_epsilon`.
#'
#' @section Evaluating cluster quality:
#' Compare cluster sizes, the proportion assigned to noise and stability across
#'   settings. Use `stability_resamples` to assess how often the groups recur in
#'   subsamples.
#'
#' @section Assigning new participants:
#' Pass the fitted model and the new data to [Cluster_Project()]. Use the nearest
#'   training core point and the fitted distance rule. A participant can remain
#'   unassigned.
#'
#' @section Limitations:
#' Projection approximates the density-based fit. A cluster specific to the new
#'   cohort cannot be discovered by projection.
#'
#' @references
#' `dbscan::hdbscan()` identifies clusters and noise points.
#'
#' Hahsler M, Piekenbrock M, Doran D (2019). dbscan: Fast Density-Based
#' Clustering with R. Journal of Statistical Software, 91(1), 1-30.
#' \doi{10.18637/jss.v091.i01}
#'
#' McInnes L, Healy J, Astels S. hdbscan: Hierarchical density based
#' clustering. *J Open Source Softw.* 2017;2(11):205.
#'
#' @inheritParams CreateClusterModel_MClust
#' @param minPts_range Candidate minimum-points settings in exploratory mode.
#' @param cluster_selection_epsilon_range Candidate extraction epsilon values.
#' @param final_minPts,final_cluster_selection_epsilon Finalized density settings.
#' @inheritSection cluster-stability-output Stability output
#' @return A fitted HDBSCAN model with cluster/noise assignments, membership
#'   probabilities, outlier scores, frozen nearest-core support thresholds, and
#'   subsample ARI/Jaccard and noise-recovery metrics. Persistence is
#'   higher-is-better, noise proportion is lower-is-better, and the extracted
#'   class count is data-derived; membership probability and outlier score are
#'   assignment diagnostics rather than candidate fit metrics. Figures sit beside what
#'   they describe: `fit_plot` reviews the density grid;
#'   `ModelInfo$plots` holds `density_review`, `persistence`,
#'   `cluster_persistence`, and `profiles`; `ModelInfo$FitDiagnostics$plots`
#'   holds the nearest-core-distance histogram and `outlier_score_by_cluster`,
#'   both measured against the same frozen reference a projected case is
#'   triaged on; `ModelFit$plots` holds
#'   membership-probability figures; and `Stability$plots` holds subsample
#'   agreement, per-cluster recovery, and noise recovery.
#' @inheritSection cluster-native-output Native output scheme
#' @param minPts Selected density minPts for finalize; do not also supply final_minPts.
#' @param epsilon Selected density epsilon for finalize; do not also supply final_cluster_selection_epsilon.
#' @export
#' @param crossfit_folds Balanced held-out novelty folds (default 5L). Only the
#'   selected returned model is calibrated; each fold refits the finalized
#'   specification and preprocessing without re-selection. Candidate, stability
#'   and benchmark refits do not recursively calibrate.
#' @seealso [Cluster_Project()],
#'   [Cluster_CompareModels()],
#'   [Cluster_CompareMethodStability()]
CreateClusterModel_HDBSCAN <- function (data, variables = NULL, method = c("exploratory", "finalize"), minPts_range = 2:10, cluster_selection_epsilon_range = c(0,
    0.05, 0.1), final_minPts = NULL, final_cluster_selection_epsilon = NULL, ZScoreType = NULL, Scaling = NULL,
    ClusterVariableName = "Cluster", seed = 23492L, stability_resamples = 0L, stability_progress = FALSE,
    stability_cores = NULL,
    minPts = NULL, epsilon = NULL, crossfit_folds = 5L)
.ClusterRunModel(match.call(expand.dots = FALSE), .CreateClusterModel_HDBSCAN, environment())

.CreateClusterModel_HDBSCAN <- function(data, variables = NULL,
    method = c("exploratory", "finalize"), minPts_range = 2:10,
    cluster_selection_epsilon_range = c(0, 0.05, 0.10), final_minPts = NULL,
    final_cluster_selection_epsilon = NULL,
    ZScoreType = NULL, Scaling = NULL,
    ClusterVariableName = "Cluster", seed = 23492L, stability_resamples = 0L,
    seed_stability = seed + 1L, stability_progress = FALSE,
    stability_cores = NULL
) {

  supplied <- list(minPts_range = !missing(minPts_range),
    cluster_selection_epsilon_range = !missing(cluster_selection_epsilon_range),
    final_minPts = !missing(final_minPts),
    final_cluster_selection_epsilon = !missing(final_cluster_selection_epsilon))
  if (!requireNamespace("dbscan", quietly = TRUE)) stop("Package 'dbscan' is required.")
  stability_resamples <- .ValidateClusterStability(
    stability_resamples, seed_stability, stability_progress, stability_cores)
  method <- .ClusterMethod(method)
  .ValidateClusterLifecycle(method,
    supplied[c("minPts_range", "cluster_selection_epsilon_range")],
    supplied[c("final_minPts", "final_cluster_selection_epsilon")])
  Scaling <- .ResolveNumericClusterScaling(ZScoreType, Scaling)
  prep <- .PrepareClusterNumeric(data, variables, Scaling)
  X <- prep$X[prep$complete_rows, , drop = FALSE]; if (!nrow(X)) stop("No complete rows available for clustering.")
  if (method == "finalize" && (is.null(final_minPts) || is.null(final_cluster_selection_epsilon))) stop("final_minPts and final_cluster_selection_epsilon are required for method = 'finalize'.")
  if (Scaling == "None" && method == "exploratory" && missing(cluster_selection_epsilon_range)) stop("Provide a scale-appropriate cluster_selection_epsilon_range when Scaling = 'None'.")
  grid <- if (method == "finalize") expand.grid(MinPts = final_minPts, Epsilon = final_cluster_selection_epsilon) else expand.grid(MinPts = minPts_range, Epsilon = cluster_selection_epsilon_range)
  fits <- lapply(seq_len(nrow(grid)), function(i) dbscan::hdbscan(X, minPts = grid$MinPts[[i]], cluster_selection_epsilon = grid$Epsilon[[i]]))
  rows <- dplyr::bind_rows(lapply(seq_along(fits), function(i) {
    f <- fits[[i]]
    sizes <- if (any(f$cluster > 0)) table(f$cluster[f$cluster > 0]) else integer()
    dplyr::tibble(
      Classes = length(sizes), MinPts = grid$MinPts[[i]],
      Epsilon = grid$Epsilon[[i]],
      Persistence = if (length(f$cluster_scores)) mean(f$cluster_scores, na.rm = TRUE) else NA_real_,
      NoiseProportion = mean(f$cluster == 0),
      MeanMembershipProbability = mean(f$membership_prob, na.rm = TRUE),
      MinClusterN = if (length(sizes)) min(sizes) else 0L,
      SizeBalance = if (length(sizes)) min(sizes) / max(sizes) else 0)
  }))
  Stability <- NULL
  if (stability_resamples > 0L) {
    stabilities <- lapply(seq_len(nrow(grid)), function(i) {
      reference <- rep(NA_integer_, nrow(prep$data)); reference[prep$complete_rows] <- fits[[i]]$cluster
      .ClusterSubsampleStability(prep$data, reference, function(boot, model_seed) {
        fitted <- .CreateClusterModel_HDBSCAN(boot, prep$variables, method = "finalize",
          final_minPts = grid$MinPts[[i]], final_cluster_selection_epsilon = grid$Epsilon[[i]],
          ZScoreType = Scaling, seed = model_seed, stability_resamples = 0L)
        dplyr::select(
          fitted$DataWithClusters, dplyr::all_of(c(".row_id", "Cluster")))
      }, stability_resamples, seed_stability + i,
      list(MinPts = grid$MinPts[[i]], Epsilon = grid$Epsilon[[i]]), noise_label = 0L,
      progress = stability_progress, stability_cores = stability_cores,
      memory_method = "hdbscan", memory_variables = prep$variables)
    })
    stability_summary <- dplyr::bind_rows(lapply(stabilities, `[[`, "summary"))
    rows <- dplyr::left_join(rows, stability_summary, by = c("MinPts", "Epsilon"))
    Stability <- .CombineClusterStabilities(stabilities, stability_resamples, seed_stability)
  }
  review <- .ClusterAHP(rows, higher = c("Persistence", "MeanMembershipProbability", "MinClusterN", "SizeBalance", "ReproducibilityScore", "NoiseSensitivity", "NoiseSpecificity"), lower = "NoiseProportion", setting = "HDBSCAN density setting")
  rows <- review$fit_table; best_i <- if (any(rows$Recommended)) which(rows$Recommended)[1] else 1L
  fit <- fits[[best_i]]; minPts <- grid$MinPts[[best_i]]
  thresholds <- tapply(fit$coredist[fit$cluster > 0], fit$cluster[fit$cluster > 0], stats::quantile, probs = .95, na.rm = TRUE)
  ind <- dplyr::tibble(
    DensityMembershipStrength = rep(NA_real_, nrow(prep$data)),
    OutlierScore = rep(NA_real_, nrow(prep$data)),
    CoreDistance = rep(NA_real_, nrow(prep$data)),
    NearestCoreDistance = rep(NA_real_, nrow(prep$data)))
  ind$DensityMembershipStrength[prep$complete_rows] <- fit$membership_prob
  ind$OutlierScore[prep$complete_rows] <- fit$outlier_scores
  ind$CoreDistance[prep$complete_rows] <- fit$coredist
  ind$NearestCoreDistance[prep$complete_rows] <-
    .HDBSCANNearestCoreDistance(X, fit$cluster)
  hdb_review <- tidyr::pivot_longer(
    rows, dplyr::all_of(intersect(
      c("Persistence", "MeanMembershipProbability", "NoiseProportion", "MinClusterN"),
      names(rows))), names_to = "Metric", values_to = "Value")
  p_density_review <- ggplot2::ggplot(
    hdb_review,
    ggplot2::aes(x = .data$MinPts, y = .data$Value,
      color = factor(.data$Epsilon), group = .data$Epsilon)) +
    ggplot2::geom_point() + ggplot2::geom_line() +
    ggplot2::facet_wrap(
      ~Metric, scales = "free_y",
      labeller = ggplot2::labeller(Metric = .ClusterMetricLabel)) +
    .SciDataColourScale() +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Density-setting review",

      x = "Minimum points", color = "Epsilon", y = "Fit metric")
  p_cluster_persistence <- if (length(fit$cluster_scores)) {
    ggplot2::ggplot(
      dplyr::tibble(
        Cluster = .ClusterFactor(seq_along(fit$cluster_scores), NULL),
        Persistence = as.numeric(fit$cluster_scores)),
      ggplot2::aes(x = .data$Cluster, y = .data$Persistence)) +
      ggplot2::geom_col(fill = "#3B5BDB") + ggplot2::theme_bw() +
      ggplot2::labs(
        title = "Cluster persistence",

        x = "Cluster", y = "Persistence")
  } else NULL
  review_space <- .ClusterReviewSpace(X)
  ModelInfo <- list(
    hdbscan_model = fit, core_points = X, core_clusters = fit$cluster,
    support_thresholds = thresholds, ReviewSpace = review_space,
    fit_table = rows, AHP = review$AHP,
    final_minPts = minPts, final_cluster_selection_epsilon = grid$Epsilon[[best_i]])
  base <- .ClusterOutput(prep, fit$cluster, ClusterVariableName, ind,
    ModelInfo, Stability = Stability)
  individual <- base$DataWithClusters
  # The frozen reference has to be built on the quantity projection actually
  # measures. A training case's core distance is a k-nearest-neighbour density
  # estimate; a projected case's is its distance to the closest training core
  # point. Triaging the second against quantiles of the first compared two
  # different scales, so the reference is built on the training cases' own
  # distance to the nearest *other* core point instead.
  ModelInfo$FitDiagnostics <- .ClusterFitDiagnostics(
    individual, "NearestCoreDistance",
    "Distance to the nearest training core point")
  ModelInfo$FitDiagnostics$plots$outlier_score_by_cluster <-
    PlotClusterDiagnostic(
      individual, "OutlierScore", "Outlier score by cluster")
  ModelInfo$plots <- .DropNullPlots(list(
    density_review = p_density_review,
    persistence = .ClusterCandidateCurve(
      rows, "Persistence", "Mean cluster persistence by minPts",
      x = "MinPts"),
    cluster_persistence = p_cluster_persistence,
    profiles = if (any(base$DataWithClusters$Cluster > 0, na.rm = TRUE)) PlotGroupBoxplot(
      dplyr::mutate(dplyr::filter(base$DataWithClusters, .data[[ClusterVariableName]] > 0),
        dplyr::across(dplyr::all_of(ClusterVariableName), factor)),
      ClusterVariableName, prep$variables)))
  base$ModelInfo <- ModelInfo
  base$ModelFit <- .ClusterModelFit(
    individual, "DensityMembershipStrength", "Density membership strength")
  if (!is.null(Stability)) Stability$plots <- .ClusterStabilityPlots(Stability)
  out <- c(list(method = method, vars_used = prep$variables, ClusterVariableName = ClusterVariableName,
                Preprocessing = list(ZScoreType = Scaling, Scaling = Scaling, ZScoreObject = prep$ZScoreObject),
                fit_plot = Cluster_PlotFitReview(rows, x = "MinPts")), base)
  out$Stability <- Stability
  out$ModelInfo_HDBSCAN <- out$ModelInfo
  out$Specification <- .ClusterSpecification(
    "HDBSCAN", prep$variables, list(seed = seed, seed_stability = seed_stability),
    out$Preprocessing, grid, list(minPts = minPts,
      epsilon = grid$Epsilon[[best_i]]), prep$complete_rows,
    list(projection = "conservative nearest-training-support assignment"))
  out$Specification$stability <- if (is.null(Stability)) NULL else Stability$settings
  class(out) <- c("Pipeline_HDBSCAN", class(out)); out
}

#' Project data onto an HDBSCAN model using conservative nearest-core support
#' @inheritParams Cluster_Project
#' @return A full-length conservative projection containing cluster/noise
#'   assignments, nearest-core distance, and support flags. `ProjectionFit`
#'   holds the projected distance histogram, the frozen-space
#'   `separation_map`, the fit-class summaries and the method-specific
#'   `nearest_core_support` plot.
#' @noRd
#' @export
Cluster_Project.Pipeline_HDBSCAN <- function (object, data, ClusterVariableName = object$ClusterVariableName, seed = 23492L, unusual_alpha = 0.01, outlier_alpha = 0.001, missing_variables = NULL, mask_recovery_threshold = 0.8, vars_cluster = NULL, min_observed = 0.5, ...) {
  .ProjectClusterNoExtraArgs(...)
  .ClusterRunProjection(match.call(expand.dots = FALSE), .ProjectCluster.Pipeline_HDBSCAN, environment())
}

.ProjectCluster.Pipeline_HDBSCAN <- function(object, data, ClusterVariableName = object$ClusterVariableName, ...) {

  prep <- .ProjectClusterNumeric(object, data); cl <- rep(NA_integer_, nrow(prep$data)); ind <- dplyr::tibble(NearestCoreDistance = rep(NA_real_, nrow(prep$data)), InTrainingSupport = rep(NA, nrow(prep$data)))
  if (any(prep$complete_rows)) {
    core_rows <- which(object$ModelInfo$core_clusters > 0)
    if (!length(core_rows)) {
      cl[prep$complete_rows] <- 0L
      ind$InTrainingSupport[prep$complete_rows] <- FALSE
    } else for (row_i in which(prep$complete_rows)) {
      ds <- sqrt(rowSums((sweep(object$ModelInfo$core_points[core_rows, , drop = FALSE], 2, prep$X[row_i, ], "-"))^2))
      nearest <- core_rows[which.min(ds)]; candidate <- object$ModelInfo$core_clusters[nearest]
      threshold <- object$ModelInfo$support_thresholds[[as.character(candidate)]]
      ind$NearestCoreDistance[row_i] <- min(ds)
      ind$InTrainingSupport[row_i] <- is.finite(threshold) && min(ds) <= threshold
      cl[row_i] <- if (isTRUE(ind$InTrainingSupport[row_i])) candidate else 0L
    }
  }
  support_data <- dplyr::filter(
    dplyr::mutate(ind, Cluster = cl), !is.na(.data$InTrainingSupport))
  p_support <- ggplot2::ggplot(
    support_data,
    ggplot2::aes(x = .data$InTrainingSupport, fill = .data$InTrainingSupport)) +
    ggplot2::geom_bar() + .SciDataFillScale() + ggplot2::theme_bw() +
    ggplot2::scale_x_discrete(labels = c(`FALSE` = "Out of support", `TRUE` = "In support")) +
    ggplot2::guides(fill = "none") +
    ggplot2::labs(
      title = "Nearest-core support against the frozen training clusters",

      x = "Nearest-core support", y = "Participants")
  base <- .ClusterOutput(
    prep, cl[prep$complete_rows], ClusterVariableName, ind, object$ModelInfo)
  individual <- base$DataWithClusters
  ProjectionFit <- .ClusterProjectionFit(
    individual, object$ModelInfo$FitDiagnostics$distance_reference,
    "NearestCoreDistance", "Distance to the nearest training core point",
    training_cluster = object$DataWithClusters$Cluster)
  ProjectionFit$plots$nearest_core_support <- p_support
  ProjectionFit$plots$separation_map <- .ClusterSeparationMap(
    object$ModelInfo$ReviewSpace, prep$X[prep$complete_rows, , drop = FALSE],
    cl[prep$complete_rows], prefix = "Projected")
  out <- c(list(vars_used = object$vars_used, ClusterVariableName = ClusterVariableName, Preprocessing = object$Specification$preprocessing), base)
  out$ModelFit <- .ClusterModelFit(
    individual, "NearestCoreDistance",
    "Distance to the nearest training core point", prefix = "Projected",
    bounded = FALSE)
  out$ProjectionFit <- ProjectionFit
  class(out) <- c("Project_HDBSCAN", class(out)); out
}

# PAM fits on cluster::daisy(metric = "gower"), so every distance this pipeline
# reports afterwards has to be the same coefficient. daisy does not treat all
# non-numeric columns alike: ordered factors are rank-scaled and compared on
# that scale, and logicals are asymmetric binary, where a shared FALSE is an
# absence of evidence and drops out of both the numerator and the denominator.
# Scoring those columns by simple matching instead produced a second, different
# metric, under which a training case could sit nearer a medoid other than the
# one PAM assigned it to.
#
# The specification is frozen at fit time: projected cases are scored against
# the training ranges and levels, not against their own cohort's.
.GowerSpecification <- function(training, variables) {
  stats::setNames(lapply(variables, function(variable) {
    values <- training[[variable]]
    if (is.logical(values)) {
      list(type = "asymm")
    } else if (is.ordered(values)) {
      list(type = "ordinal", levels = levels(values))
    } else if (is.numeric(values)) {
      list(type = "interval", range = diff(range(values, na.rm = TRUE)))
    } else {
      list(type = "nominal", levels = levels(factor(values)))
    }
  }), variables)
}

# Map a column onto the numeric scale its Gower contribution is measured on.
.GowerEncode <- function(values, specification) {
  switch(specification$type,
    interval = as.numeric(values),
    # daisy replaces an ordinal variable by its rank and rescales to [0, 1],
    # then treats the result as interval.
    ordinal = {
      codes <- as.integer(factor(as.character(values), levels = specification$levels))
      if (length(specification$levels) > 1L) {
        (codes - 1) / (length(specification$levels) - 1)
      } else as.numeric(codes) * 0
    },
    asymm = as.numeric(as.logical(values)),
    nominal = as.integer(factor(as.character(values), levels = specification$levels)))
}

.GowerToMedoids <- function(data, medoids, variables, specification) {
  numerator <- matrix(0, nrow(data), nrow(medoids))
  denominator <- matrix(0, nrow(data), nrow(medoids))
  for (variable in variables) {
    this_spec <- specification[[variable]]
    x <- .GowerEncode(data[[variable]], this_spec)
    y <- .GowerEncode(medoids[[variable]], this_spec)
    contribution <- switch(this_spec$type,
      interval = if (is.na(this_spec$range) || this_spec$range == 0) {
        matrix(0, length(x), length(y))
      } else abs(outer(x, y, "-")) / this_spec$range,
      ordinal = abs(outer(x, y, "-")),
      outer(x, y, function(a, b) as.numeric(a != b)))
    weight <- outer(!is.na(x), !is.na(y), "&")
    if (identical(this_spec$type, "asymm")) {
      # `%in%` rather than `==` so a missing value never produces an NA weight.
      weight <- weight & !outer(x %in% 0, y %in% 0, "&")
    }
    contribution[!weight] <- 0
    numerator <- numerator + contribution
    denominator <- denominator + weight
  }
  ifelse(denominator > 0, numerator / denominator, NA_real_)
}

#' Fit a projectable Gower-distance PAM model for mixed clinical data
#'
#' @description Calculate Gower distances and partition participants around medoids. A medoid is
#'   an observed participant who represents the group.
#'
#' @section Data requirements:
#' Combine numeric measurements, factors, ordered factors and binary indicators. Use
#'   one row per participant.
#'
#' @section Choosing the number of clusters:
#' Use `method = "exploratory"` to compare cluster counts in `k_range`. Use `method =
#'   "finalize"` with `final_k` to fit the selected solution.
#'
#' @section Evaluating cluster quality:
#' Compare silhouette widths and inspect the profiles of the selected medoids. Use
#'   `stability_resamples` to assess how often the groups recur in subsamples.
#'
#' @section Assigning new participants:
#' Pass the fitted model and the new data to [Cluster_Project()]. Calculate Gower
#'   distances to the saved training medoids and assign the closest group.
#'
#' @section Limitations:
#' Check the coding of binary and ordered variables. Coding a nominal group as a
#'   number changes the distances.
#'
#' @references
#' `cluster::daisy()` calculates Gower dissimilarities for `cluster::pam()`.
#'
#' Maechler M, Rousseeuw P, Struyf A, Hubert M, Hornik K (2026). cluster:
#' Cluster Analysis Basics and Extensions. R package version 2.1.8.2.
#' \doi{10.32614/CRAN.package.cluster}
#'
#' Gower JC. A general coefficient of similarity and some of its
#' properties. *Biometrics.* 1971;27:857-871. Kaufman L, Rousseeuw PJ.
#' *Finding Groups in Data*. Wiley; 1990.
#'
#' @param data Data frame containing numeric, logical, factor, or ordered variables.
#' @param variables Variables used for clustering.
#' @param method Either `"exploratory"` or `"finalize"`.
#' @param k_range Candidate medoid counts in exploratory mode.
#' @param final_k Final medoid count in finalized mode.
#' @param seed Root random seed; stability uses seed + 1. Random seed.
#' @param stability_resamples Number of 90% participant subsample refits.
#' @param stability_progress Whether to print subsample progress messages.
#' @param stability_cores Number of workers for stability refits. `NULL` uses
#'   a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of
#'   available RAM. Explicit values warn when their estimated memory exceeds
#'   this budget.
#' @param ClusterVariableName Output cluster column name.
#' @inheritSection cluster-stability-output Stability output
#' @return A fitted PAM model with frozen medoids, numeric ranges, categorical
#'   levels, silhouette and medoid-distance metrics in `ModelInfo$fit_table`,
#'   and subsample stability. Mean silhouette is higher-is-better and mean
#'   assigned-medoid Gower distance is lower-is-better (a dissimilarity, not a
#'   probability). Figures sit beside what they describe:
#'   `fit_plot` reviews candidates; `ModelInfo$plots` holds `silhouette` (the
#'   per-participant profile from the selected PAM solution),
#'   `silhouette_by_k`, `gower_map`, `categorical_composition`,
#'   `categorical_composition_by_cluster`, `categorical_enrichment`, and
#'   `profiles`; `ModelInfo$FitDiagnostics$plots` holds the medoid-distance
#'   histogram;
#'   `ModelFit$plots` holds assignment-margin figures; and `Stability$plots`
#'   holds cluster-recovery and complementary stability diagnostics.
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
CreateClusterModel_Gower_PAM <- function (data, variables = NULL, method = c("exploratory", "finalize"), k_range = 2:10, final_k = NULL,
    ClusterVariableName = "Cluster", seed = 23492L, stability_resamples = 0L, stability_progress = FALSE,
    stability_cores = NULL,
    k = NULL, crossfit_folds = 5L)
.ClusterRunModel(match.call(expand.dots = FALSE), .CreateClusterModel_Gower_PAM, environment())

.CreateClusterModel_Gower_PAM <- function(data, variables = NULL,
    method = c("exploratory", "finalize"), k_range = 2:10, final_k = NULL,
    ClusterVariableName = "Cluster", seed = 23492L, stability_resamples = 0L,
    seed_stability = seed + 1L, stability_progress = FALSE,
    stability_cores = NULL
) {

  supplied <- list(k_range = !missing(k_range), final_k = !missing(final_k))
  if (!requireNamespace("cluster", quietly = TRUE)) stop("Package 'cluster' is required.")
  stability_resamples <- .ValidateClusterStability(
    stability_resamples, seed_stability, stability_progress, stability_cores)
  if (!is.data.frame(data)) stop("data must be a data frame.")
  if (is.null(variables)) variables <- names(data)
  if (length(setdiff(variables, names(data)))) stop("data is missing required clustering variables.")
  df_scidr <- .AddClusterRowID(data)
  method <- .ClusterMethod(method)
  .ValidateClusterLifecycle(method, supplied["k_range"], supplied["final_k"])
  complete <- stats::complete.cases(df_scidr[variables]); if (sum(complete) < 2) stop("Fewer than two complete rows are available.")
  training <- df_scidr[complete, variables, drop = FALSE]
  ks <- if (method == "finalize") { if (is.null(final_k)) stop("final_k is required for method = 'finalize'."); final_k } else k_range
  ks <- sort(unique(as.integer(ks[ks >= 2 & ks < nrow(training)])))
  if (!length(ks)) stop("k_range must contain a value from 2 to n_complete_rows - 1.")
  # One dissimilarity for every candidate k, for the training map, and as the
  # reference the frozen specification below has to reproduce.
  training_dissimilarity <- cluster::daisy(training, metric = "gower")
  fits <- lapply(ks, function(k) cluster::pam(training_dissimilarity, k = k, diss = TRUE))
  rows <- dplyr::bind_rows(lapply(seq_along(fits), function(i) dplyr::tibble(
    Classes = ks[[i]], Silhouette = fits[[i]]$silinfo$avg.width,
    MinClusterN = min(fits[[i]]$clusinfo[, "size"]),
    SizeBalance = min(fits[[i]]$clusinfo[, "size"]) /
      max(fits[[i]]$clusinfo[, "size"]),
    MeanMedoidDistance = fits[[i]]$objective[[2]])))
  Stability <- NULL
  if (stability_resamples > 0L) {
    stabilities <- lapply(seq_along(ks), function(i) {
      reference <- rep(NA_integer_, nrow(df_scidr)); reference[complete] <- fits[[i]]$clustering
      .ClusterSubsampleStability(df_scidr, reference, function(boot, model_seed) {
        fitted <- .CreateClusterModel_Gower_PAM(boot, variables, method = "finalize",
          final_k = ks[[i]], seed = model_seed, stability_resamples = 0L)
        dplyr::select(
          fitted$DataWithClusters, dplyr::all_of(c(".row_id", "Cluster")))
      }, stability_resamples, seed_stability + i, list(Classes = ks[[i]]),
      progress = stability_progress, preserve_levels = variables,
      stability_cores = stability_cores, memory_method = "gower_pam",
      memory_variables = variables)
    })
    stability_summary <- dplyr::bind_rows(lapply(stabilities, `[[`, "summary"))
    rows <- dplyr::left_join(rows, stability_summary, by = "Classes")
    Stability <- .CombineClusterStabilities(stabilities, stability_resamples, seed_stability)
  }
  review <- .ClusterAHP(rows, higher = c("Silhouette", "MinClusterN", "SizeBalance", "ReproducibilityScore"), lower = "MeanMedoidDistance", setting = "Gower/PAM k")
  rows <- review$fit_table; best_i <- if (any(rows$Recommended)) which(rows$Recommended)[1] else 1L
  fit <- fits[[best_i]]; k <- ks[[best_i]]
  gower_specification <- .GowerSpecification(training, variables)
  ranges <- lapply(training, function(x) if (is.numeric(x)) diff(range(x, na.rm = TRUE)) else NA_real_)
  medoids <- training[fit$id.med, , drop = FALSE]
  prep <- list(data = df_scidr, complete_rows = complete, variables = variables)
  d <- .GowerToMedoids(training, medoids, variables, gower_specification)
  ind <- dplyr::tibble(DistanceToMedoid = rep(NA_real_, nrow(prep$data)), AssignmentMargin = rep(NA_real_, nrow(prep$data)))
  ind$DistanceToMedoid[complete] <- apply(d, 1, min); ind$AssignmentMargin[complete] <- apply(d, 1, function(x) diff(sort(x))[1])
  categorical <- variables[!vapply(training, is.numeric, logical(1))]
  numeric_variables <- variables[vapply(training, is.numeric, logical(1))]
  p_categorical <- Cluster_PlotComposition(training, categorical, fit$clustering)
  p_categorical_by_cluster <- Cluster_PlotComposition(
    training, categorical, fit$clustering, facet_by = "cluster")
  p_categorical_enrichment <- Cluster_PlotComposition(
    training, categorical, fit$clustering, style = "enrichment")
  # The Gower configuration is frozen so the training map stays the reference
  # picture; projected cases are reviewed against the medoids instead, because
  # classical scaling has no exact out-of-sample extension.
  gower_coordinates <- stats::cmdscale(training_dissimilarity, k = 2L)
  gower_assignment <- as.data.frame(gower_coordinates)
  names(gower_assignment) <- c("GowerDimension1", "GowerDimension2")
  gower_assignment[[ClusterVariableName]] <- fit$clustering
  p_gower_map <- Cluster_PlotMap(
    gower_assignment, "GowerDimension1", "GowerDimension2", ClusterVariableName,
    title = "Training cluster review map",

    xlab = "Gower dimension 1", ylab = "Gower dimension 2")
  ModelInfo <- list(
    pam_model = fit, medoids = medoids, ranges = ranges,
    levels = lapply(training, levels),
    GowerSpecification = gower_specification,
    GowerCoordinates = gower_assignment,
    silhouette = fit$silinfo$widths, fit_table = rows, AHP = review$AHP,
    final_k = k)
  base <- .ClusterOutput(prep, fit$clustering, ClusterVariableName, ind,
    ModelInfo, Stability = Stability)
  individual <- base$DataWithClusters
  ModelInfo$FitDiagnostics <- .ClusterFitDiagnostics(
    individual, "DistanceToMedoid", "Gower distance to assigned medoid")
  ModelInfo$plots <- .DropNullPlots(list(
    silhouette = Cluster_PlotSilhouette(
      fit$silinfo$widths, paste0("Silhouette profile (k = ", k, ")")),
    silhouette_by_k = .ClusterCandidateCurve(
      rows, "Silhouette", "Average silhouette width by k",
      "Average silhouette width"),
    medoid_distance_by_k = .ClusterCandidateCurve(
      rows, "MeanMedoidDistance", "Mean distance to medoid by k"),
    categorical_composition = p_categorical,
    categorical_composition_by_cluster = p_categorical_by_cluster,
    categorical_enrichment = p_categorical_enrichment,
    profiles = if (length(numeric_variables)) {
      PlotGroupBoxplot(dplyr::mutate(base$DataWithClusters, dplyr::across(dplyr::all_of(ClusterVariableName), factor)), ClusterVariableName, numeric_variables)
    } else p_categorical))
  base$ModelInfo <- ModelInfo
  base$ModelFit <- .ClusterModelFit(
    individual, "AssignmentMargin",
    "Gower distance margin to the second-nearest medoid", bounded = FALSE)
  if (!is.null(Stability)) Stability$plots <- .ClusterStabilityPlots(Stability)
  out <- c(list(method = method, vars_used = variables, ClusterVariableName = ClusterVariableName, Preprocessing = list(Scaling = "Gower", ZScoreObject = NULL), fit_plot = Cluster_PlotFitReview(rows)), base)
  out$Stability <- Stability
  out$ModelInfo_GowerPAM <- out$ModelInfo
  out$Specification <- .ClusterSpecification(
    "GowerPAM", variables, list(seed = seed, seed_stability = seed_stability),
    out$Preprocessing, dplyr::select(rows, dplyr::any_of("Classes")),
    list(k = k), complete,
    list(distance_metric = "Gower distance to frozen medoid", levels = ModelInfo$levels))
  out$Specification$stability <- if (is.null(Stability)) NULL else Stability$settings
  class(out) <- c("Pipeline_Gower_PAM", class(out)); out
}

#' Project data onto a Gower + PAM model
#' @inheritParams Cluster_Project
#' @return A full-length projection using frozen Gower ranges, levels, and
#'   medoids. `ModelFit` holds the distance to the assigned medoid and the
#'   margin to the second-nearest medoid; `ProjectionFit` triages every case
#'   against the frozen training distance reference and holds the projected
#'   distance histogram, a `medoid_map` placing cases by their two nearest
#'   medoid distances, fit-class summaries, and the fit-class bar.
#' @noRd
#' @export
Cluster_Project.Pipeline_Gower_PAM <- function (object, data, ClusterVariableName = object$ClusterVariableName, seed = 23492L, unusual_alpha = 0.01, outlier_alpha = 0.001, missing_variables = NULL, mask_recovery_threshold = 0.8, vars_cluster = NULL, min_observed = 0.5, ...) {
  .ProjectClusterNoExtraArgs(...)
  .ClusterRunProjection(match.call(expand.dots = FALSE), .ProjectCluster.Pipeline_Gower_PAM, environment())
}

.ProjectCluster.Pipeline_Gower_PAM <- function(object, data, ClusterVariableName = object$ClusterVariableName, ...) {

  if (length(setdiff(object$vars_used, names(data)))) stop("data is missing required clustering variables.")
  data <- .AddClusterRowID(data, "data")
  specification <- object$ModelInfo$GowerSpecification
  out_of_support <- dplyr::bind_rows(lapply(object$vars_used, function(variable) {
    # Only the categorical scales carry a closed set of admissible values, so
    # they are the ones a projected cohort can fall outside of.
    this_spec <- specification[[variable]]
    if (!this_spec$type %in% c("nominal", "ordinal")) return(dplyr::tibble())
    known <- this_spec$levels
    if (is.null(known)) return(dplyr::tibble())
    observed <- as.character(data[[variable]])
    bad <- !is.na(observed) & !observed %in% known
    if (!any(bad)) return(dplyr::tibble())
    dplyr::tibble(.row_id = data$.row_id[bad], Variable = variable,
      Value = observed[bad], Issue = "category absent from training")
  }))
  new_df_supported <- data
  if (nrow(out_of_support)) {
    for (variable in unique(out_of_support$Variable)) {
      rows <- match(
        out_of_support$.row_id[out_of_support$Variable == variable],
        new_df_supported$.row_id)
      new_df_supported[[variable]][rows] <- NA
    }
    warning("Projected Gower/PAM data contain categories absent from training; affected rows are out of support.", call. = FALSE)
  }
  prep <- list(data = new_df_supported, complete_rows = stats::complete.cases(new_df_supported[object$vars_used]),
               variables = object$vars_used)
  d <- .GowerToMedoids(
    prep$data[prep$complete_rows, object$vars_used, drop = FALSE],
    object$ModelInfo$medoids, object$vars_used, specification)
  cl <- rep(NA_integer_, nrow(prep$data)); cl[prep$complete_rows] <- max.col(-d)
  ind <- dplyr::tibble(DistanceToMedoid = rep(NA_real_, nrow(prep$data)), AssignmentMargin = rep(NA_real_, nrow(prep$data))); ind$DistanceToMedoid[prep$complete_rows] <- apply(d, 1, min); ind$AssignmentMargin[prep$complete_rows] <- apply(d, 1, function(x) diff(sort(x))[1])
  # Classical scaling cannot place new cases in the frozen training
  # configuration, so projected cases are reviewed in medoid-distance space:
  # how close each case sits to its own medoid versus its closest rival.
  sorted_distances <- t(apply(d, 1, sort))
  distance_plot_data <- data.frame(
    NearestMedoidDistance = sorted_distances[, 1],
    SecondNearestMedoidDistance = sorted_distances[, min(2L, ncol(sorted_distances))],
    Cluster = cl[prep$complete_rows])
  p_medoid_map <- Cluster_PlotMap(
    distance_plot_data, "NearestMedoidDistance", "SecondNearestMedoidDistance",
    "Cluster", title = "Projected cluster review map",

    xlab = "Gower distance to assigned medoid",
    ylab = "Gower distance to second-nearest medoid") +
    ggplot2::geom_abline(
      slope = 1, intercept = 0, linetype = "dashed", color = "grey40")
  base <- .ClusterOutput(
    prep, cl[prep$complete_rows], ClusterVariableName, ind, object$ModelInfo)
  individual <- base$DataWithClusters
  ProjectionFit <- .ClusterProjectionFit(
    individual, object$ModelInfo$FitDiagnostics$distance_reference,
    "DistanceToMedoid", "Gower distance to assigned medoid",
    training_cluster = object$DataWithClusters$Cluster)
  ProjectionFit$out_of_support <- out_of_support
  ProjectionFit$plots$medoid_map <- p_medoid_map
  out <- c(list(vars_used = object$vars_used, ClusterVariableName = ClusterVariableName, Preprocessing = object$Specification$preprocessing), base)
  out$ModelFit <- .ClusterModelFit(
    individual, "AssignmentMargin",
    "Gower distance margin to the second-nearest medoid", prefix = "Projected",
    bounded = FALSE)
  out$ProjectionFit <- ProjectionFit
  class(out) <- c("Project_GowerPAM", class(out)); out
}

# Canonical metadata only; retired aliases are not emitted.
.ClusterMetadataAliases <- function(metadata) metadata
