.ClusterMaskKey <- function(mask) {
  mask <- sort(mask, method = "radix")
  paste0(nchar(mask, type = "bytes"), ":", mask, collapse = "|")
}

.ClusterValidateMask <- function(variables, mask) {
  if (!is.character(mask) || anyNA(mask) || anyDuplicated(mask) || any(!mask %in% variables))
    stop("mask must contain unique training variable names.", call. = FALSE)
  if (length(mask) == length(variables)) stop("Cannot mask every training variable.", call. = FALSE)
  if (length(mask) > length(variables) / 2) warning("More than half of the training variables are masked.", call. = FALSE)
  sort(mask, method = "radix")
}

# Quantiles carry both sides of ties so a repeated score is not treated as a
# continuous observation. No row order or person identifier is retained.
.ClusterQuantileReference <- function(values, quantiles = 1000L, unusual_alpha = .01, outlier_alpha = .001) {
  values <- sort(values[is.finite(values)])
  n <- length(values)
  if (!n) stop("No finite training reference scores are available.", call. = FALSE)
  probabilities <- seq(0, 1, length.out = quantiles)
  knots <- unname(stats::quantile(values, probabilities, type = 1L))
  lower <- findInterval(knots, values, left.open = TRUE)
  upper <- findInterval(knots, values)
  policy <- .SOMDistancePolicy(n, unusual_alpha, outlier_alpha, inform = FALSE)
  Boundary <- function(alpha) {
    allowed <- floor(alpha * (n + 1) - 1 + 1e-10)
    if (allowed < 0) Inf else if (allowed >= n) -Inf else values[n - allowed]
  }
  list(n = as.integer(n), probabilities = probabilities, values = knots,
    less = as.numeric(lower), at_most = as.numeric(upper), mean = mean(values), sd = stats::sd(values),
    minimum = min(values), maximum = max(values), policy = policy,
    boundaries = c(unusual = Boundary(policy$unusual_cutoff), outlier = Boundary(policy$outlier_cutoff)),
    approximation = "Empirical type-1 quantiles; linear interpolation of ranks between distinct knots; exact tie ranks and exported decision boundaries.")
}

.ClusterReferenceP <- function(score, reference) {
  knots <- reference$values
  unique_knots <- !duplicated(knots)
  x <- knots[unique_knots]
  rank <- reference$less[unique_knots]
  p <- rep(NA_real_, length(score))
  valid <- is.finite(score)
  if (!any(valid)) return(p)
  below <- if (length(x) == 1L) ifelse(score[valid] <= x, 0, reference$n) else
    stats::approx(x, rank, xout = score[valid], rule = 2L, ties = "ordered")$y
  # Interpolate from the upper tie rank on the left to the lower tie rank on
  # the right; otherwise large point masses bias the whole following interval.
  index <- findInterval(score[valid], x)
  between <- index > 0L & index < length(x) & !score[valid] %in% x
  if (any(between)) {
    j <- index[between]
    left <- reference$at_most[unique_knots][j]
    right <- rank[j + 1L]
    fraction <- (score[valid][between] - x[j]) / (x[j + 1L] - x[j])
    below[between] <- left + fraction * (right - left)
  }
  below[score[valid] < min(x)] <- 0
  below[score[valid] > max(x)] <- reference$n
  p[valid] <- (1 + reference$n - below) / (reference$n + 1)
  p
}

.ClusterMaskedMoments <- function(scored) {
  .NativeScoreMoments(list(main = scored$main, reconstruction = scored$reconstruction))
}

.ClusterMaskedScores <- function(scored, moments) {
  if (is.null(moments)) return(scored$main)
  (scored$main - moments$main[["center"]]) / moments$main[["sd"]] +
    (scored$reconstruction - moments$error[["center"]]) / moments$error[["sd"]]
}

.ClusterMaskedHDBSCAN <- function(parameters, training, observed) {
  if (is.null(parameters$cores)) return(parameters)
  x <- .ClusterObservedMatrix(parameters, training, observed)
  x <- x[rowSums(!is.finite(x)) == 0L, , drop = FALSE]
  if (nrow(x) < parameters$minPts) stop("Too few training people to calibrate masked HDBSCAN support.", call. = FALSE)
  distances <- dbscan::kNNdist(x, k = parameters$minPts - 1L)
  full <- .ClusterObservedMatrix(parameters, training, parameters$variables)
  valid <- rowSums(!is.finite(full)) == 0L
  # Labels are inherited from the frozen full-variable core profiles.
  labels <- rep(0L, nrow(full))
  nearest <- .ClusterPrototypeScore(full[valid, , drop = FALSE], parameters$cores)
  labels[valid] <- ifelse(nearest$main <= sqrt(.Machine$double.eps),
    parameters$core_clusters[nearest$cluster], 0L)
  eligible <- rowSums(!is.finite(.ClusterObservedMatrix(parameters, training, observed))) == 0L
  parameters$support_thresholds <- tapply(distances, labels[eligible], stats::quantile, probs = .95, na.rm = TRUE)
  parameters
}

.ClusterRecovery <- function(full, masked, boundary, full_boundary, mask, labels, threshold = .8) {
  valid <- !is.na(full)
  clusters <- sort(setdiff(unique(full[valid]), 0L))
  newly <- boundary %in% TRUE & !(full_boundary %in% TRUE)
  paired <- valid & !is.na(masked)
  ari <- if (sum(paired) >= 2L) mclust::adjustedRandIndex(full[paired], masked[paired]) else NA_real_
  if (is.nan(ari) && length(unique(full[paired])) == 1L && length(unique(masked[paired])) == 1L) ari <- 1
  df_Cluster <- dplyr::bind_rows(lapply(clusters, function(k) {
    own <- valid & full == k
    assigned <- !is.na(masked) & masked == k
    tibble::tibble(Cluster = as.integer(k), N = sum(own),
      Recall = sum(own & assigned) / sum(own),
      Precision = if (sum(assigned)) sum(own & assigned) / sum(assigned) else NA_real_,
      NewlyBoundaryPct = if (all(is.na(boundary))) NA_real_ else 100 * mean(newly[own]))
  }))
  df_Cluster$Recovered <- df_Cluster$Recall >= threshold
  levels <- as.character(sort(unique(c(full[valid], masked[!is.na(masked)]))))
  confusion <- table(Full = factor(as.character(full[valid]), levels = levels),
    Masked = factor(ifelse(is.na(masked[valid]), "Unmapped", as.character(masked[valid])), levels = c(levels, "Unmapped")))
  good <- df_Cluster$Cluster[df_Cluster$Recovered]
  bad <- df_Cluster$Cluster[!df_Cluster$Recovered]
  verdict <- paste0("Without ", paste(unname(labels[mask]), collapse = ", "), ": ",
    if (length(good)) paste0("clusters ", paste(good, collapse = ", "), " recovered") else "no clusters recovered",
    " (at least ", round(100 * threshold), "% stay)",
    if (length(bad)) paste0("; clusters ", paste(bad, collapse = ", "), " not reliably recovered (",
      paste0(round(100 * df_Cluster$Recall[!df_Cluster$Recovered]), "% stay", collapse = ", "), ")") else "", ".")
  list(overall = tibble::tibble(MeanARI = ari, UnchangedPct = 100 * mean(!is.na(masked[valid]) & masked[valid] == full[valid]),
    NewlyBoundaryPct = if (all(is.na(boundary))) NA_real_ else 100 * mean(newly[valid]),
    N = sum(valid), PairedN = sum(paired)), by_cluster = df_Cluster, confusion = confusion,
    threshold = threshold, verdict = verdict)
}

.ClusterRecoveryThreshold <- function(check, threshold, mask, labels) {
  check$threshold <- threshold
  check$by_cluster$Recovered <- check$by_cluster$Recall >= threshold
  df_Cluster <- check$by_cluster
  check$verdict <- paste0("Without ", paste(unname(labels[mask]), collapse = ", "), ": ",
    paste(vapply(seq_len(nrow(df_Cluster)), function(i) paste0("cluster ", df_Cluster$Cluster[i],
      if (df_Cluster$Recovered[i]) " recovered (" else " not reliably recovered (",
      round(100 * df_Cluster$Recall[i]), "% stay)"), character(1)), collapse = "; "),
    "; recovery threshold ", round(100 * threshold), "%.")
  check$verdict <- paste0(check$verdict, " Mean ARI ", sprintf("%.3f", check$overall$MeanARI),
    "; calibration source: ", check$calibration_source %||% "training_rows", ".")
  check
}

.ClusterMaskedReference <- function(model, mask, gaussian_bandwidth = NULL, reference_quantiles = 1000L) {
  parameters <- .ClusterProjectionParameters(model)
  observed <- setdiff(parameters$variables, mask)
  training <- model$DataWithClusters
  if (is.null(training)) stop("Masked calibration needs training data. Run Cluster_PrepareMask() on the full model and re-export with Cluster_CreateShareableModel().", call. = FALSE)
  slot <- if (parameters$som) "ModelInfo_SOM" else .ClusterNativeInfo(model)
  reference <- model[[slot]]$ProjectionReference
  frozen <- if (parameters$som) reference$crossfit$codebooks else reference$fold_models
  if (!length(frozen)) {
    if (is.null(.ClusterGetSynthetic(model))) model <- .ClusterAttachSynthetic(model)
    return(.ClusterSyntheticCalibration(model, mask, reference_quantiles))
  }
  if (parameters$som) {
    fold <- reference$crossfit$distances[["Fold"]] %||% reference$crossfit$distances[["fold"]]
    books <- reference$crossfit$codebooks
    x <- .SOMTrainingMatrix(model)
    eligible <- !is.na(training$SOM_Node)
    x <- as.matrix(x)
    if (nrow(x) == nrow(training)) x <- x[eligible, , drop = FALSE]
    if (nrow(x) != sum(eligible)) stop("SOM training scores are not aligned to eligible people.", call. = FALSE)
    if (length(fold) == nrow(training)) fold <- fold[eligible]
    if (length(fold) != nrow(x)) stop("SOM cross-fit folds are not aligned to training people.", call. = FALSE)
    distance <- rep(NA_real_, nrow(x))
    residual <- matrix(NA_real_, nrow(x), length(observed), dimnames = list(NULL, observed))
    dimensions <- match(observed, parameters$variables)
    for (j in seq_along(books)) {
      held <- which(fold == j)
      mapped <- .ClusterPrototypeScore(x[held, dimensions, drop = FALSE], books[[j]][, dimensions, drop = FALSE])
      distance[held] <- mapped$main
      residual[held, ] <- x[held, dimensions, drop = FALSE] - books[[j]][mapped$cluster, dimensions, drop = FALSE]
    }
    source <- gaussian_bandwidth %||% parameters$settings$bandwidth_source
    if (identical(parameters$settings$soft_kernel, "gaussian")) {
      if (is.null(source)) stop("Legacy Gaussian bandwidth provenance is unknown. Use Cluster_PrepareMask(..., gaussian_bandwidth = 'auto') or 'stored'.", call. = FALSE)
      if (source == "auto") {
        bandwidth <- stats::median(distance[is.finite(distance)])
        parameters$settings$soft_bandwidth <- if (is.finite(bandwidth) && bandwidth > 0) bandwidth else 1
      }
      parameters$settings$bandwidth_source <- source
    }
    moments <- NULL
    residual_reference <- lapply(seq_along(observed), function(i) .ClusterQuantileReference(residual[, i]^2, reference_quantiles))
    names(residual_reference) <- observed
    fold_models <- lapply(books, function(book) list(codes = book))
  } else {
    fold <- reference$crossfit$Fold
    fold_models <- reference$fold_models
    if (is.null(fold)) stop("Masked calibration requires stored cross-fit folds; refit the full model.", call. = FALSE)
    distance <- rep(NA_real_, nrow(training))
    for (j in seq_along(fold_models)) {
      fitted <- .ClusterMaskedHDBSCAN(fold_models[[j]], training[!is.na(fold) & fold != j, , drop = FALSE], observed)
      scored_training <- .ClusterParameterScore(fitted, training[!is.na(fold) & fold != j, , drop = FALSE], observed)
      fold_moments <- .ClusterMaskedMoments(scored_training)
      held <- which(fold == j)
      distance[held] <- .ClusterMaskedScores(.ClusterParameterScore(fitted, training[held, , drop = FALSE], observed), fold_moments)
    }
    df_Eligible <- training[!is.na(training$Cluster), , drop = FALSE]
    parameters <- .ClusterMaskedHDBSCAN(parameters, df_Eligible, observed)
    moments <- .ClusterMaskedMoments(.ClusterParameterScore(parameters, df_Eligible, observed))
    residual_reference <- NULL
  }
  eligible <- !is.na(training$Cluster)
  # Do not rescue originally incomplete people during the training comparison.
  masked <- .ClusterParameterScore(parameters, training[eligible, , drop = FALSE], observed)
  check <- .ClusterRecovery(training$Cluster[eligible], masked$cluster, masked$boundary,
    training$Flag_BoundaryParticipant[eligible], mask, parameters$labels)
  structure <- if (parameters$som && parameters$probabilistic && length(observed) >= 2L) {
    z <- as.matrix(.SOMTrainingMatrix(model))
    if (nrow(z) == nrow(training)) z <- z[eligible, , drop = FALSE]
    if (nrow(z) != sum(eligible)) stop("Structure training scores are not aligned to eligible people.", call. = FALSE)
    z <- z[, match(observed, parameters$variables), drop = FALSE]
    colnames(z) <- observed
    .StructureReference(z, training$Cluster[eligible], model$ModelInfo_SOM$ProjectionReference$structure$control %||% list())
  } else NULL
  list(mask = sort(mask, method = "radix"), observed = observed, parameters = parameters, moments = moments,
    source_signature = digest::digest(.ClusterProjectionParameters(model), algo = "xxhash64"),
    reference = .ClusterQuantileReference(distance, reference_quantiles), residual_reference = residual_reference,
    mask_check = check, recovery_assignments = masked$cluster, scoring_version = 1L,
    fold_models = fold_models, structure = structure,
    group_reference = if (parameters$som) .ClusterGroupReference(distance, masked$node, parameters) else NULL,
    cluster_profiles = if (parameters$som) lapply(model$ModelInfo_SOM$ProjectionReference$cluster_profiles,
      function(x) unname(x[match(observed, parameters$variables)])) else NULL,
    cluster_proportions = prop.table(table(masked$cluster)),
    node_proportions = if (parameters$som) prop.table(table(masked$node)) else NULL)
}

.ClusterGroupReference <- function(distance, nodes, parameters) {
  levels <- sort(unique(c(.01, .05, .10, parameters$settings$group_screen_alpha %||% .05)))
  p <- .SOMTrainingConformalP(distance)
  sorted <- sort(distance[is.finite(distance)])
  n <- length(sorted)
  list(summary = TRUE, n = sum(is.finite(distance)), node_counts = tabulate(nodes[is.finite(p)], nrow(parameters$codes)),
    projection_boundaries = stats::setNames(vapply(levels, function(level) {
      allowed <- floor(level * (n + 1) - 1 + 1e-10)
      if (allowed < 0) Inf else sorted[n - allowed]
    }, numeric(1)), as.character(levels)),
    node_unusual = stats::setNames(lapply(levels, function(level)
      tabulate(nodes[is.finite(p) & p <= level], nrow(parameters$codes))), as.character(levels)))
}

#' Prepare reusable calibration for a missing-variable projection
#'
#' @description Prepare a clustering model for a cohort that is missing one or more
#' training variables. Save the returned model to reuse the same set of
#' omitted variables.
#'
#' @param model A full fitted clustering model with training data and folds.
#' @param mask Character vector of training variables to omit.
#' @param gaussian_bandwidth `NULL` follows saved provenance. `"auto"`
#'   recalculates the Gaussian SOM bandwidth from masked cross-fitted training
#'   distances; `"stored"` preserves its saved value. Legacy Gaussian models
#'   without provenance require an explicit choice.
#' @return A copy of the fitted model with a reusable masked-reference cache.
#'   Assign the return value to retain it across calls and serialization.
#' @export
#' @seealso [Cluster_Project()],
#'   [Cluster_CreateShareableModel()],
#'   [Cluster_PlotMaskRecovery()]
Cluster_PrepareMask <- function(model, mask, gaussian_bandwidth = NULL) {
  if (!is.null(gaussian_bandwidth)) gaussian_bandwidth <- match.arg(gaussian_bandwidth, c("auto", "stored"))
  mask <- .ClusterValidateMask(model$vars_used, mask)
  if (!length(mask)) return(model)
  key <- .ClusterMaskKey(mask)
  cached <- model$MaskedProjectionCache[[key]]
  signature <- digest::digest(.ClusterProjectionParameters(model), algo = "xxhash64")
  if (!is.null(cached) && identical(cached$source_signature, signature) && (is.null(gaussian_bandwidth) ||
      identical(cached$parameters$settings$bandwidth_source, gaussian_bandwidth))) return(model)
  if (!is.null(model$ProjectionParameters) || is.null(model$DataWithClusters))
    stop("Masked calibration needs training data. Run Cluster_PrepareMask() on the full model and re-export with Cluster_CreateShareableModel().", call. = FALSE)
  seed <- model$Specification$seed %||% 23492L
  model$MaskedProjectionCache[[key]] <- .WithClusterSeed(seed,
    .ClusterMaskedReference(model, mask, gaussian_bandwidth))
  if (is.null(model$MaskedProjectionCache[[key]]$calibration_source))
    model$MaskedProjectionCache[[key]]$calibration_source <- "prepared"
  model$MaskedProjectionCache[[key]]$mask_check$calibration_source <- model$MaskedProjectionCache[[key]]$calibration_source
  parameters <- .ClusterProjectionParameters(model)
  slot <- if (parameters$som) "ModelInfo_SOM" else .ClusterNativeInfo(model)
  if (parameters$som && !length(model[[slot]]$ProjectionReference$crossfit$codebooks) &&
      length(model$MaskedProjectionCache[[key]]$fold_models)) {
    model[[slot]]$ProjectionReference$crossfit$codebooks <- lapply(
      model$MaskedProjectionCache[[key]]$fold_models, function(x) x$codes)
  } else if (!parameters$som && is.null(model[[slot]]$ProjectionReference$fold_models)) {
    model[[slot]]$ProjectionReference$fold_models <- model$MaskedProjectionCache[[key]]$fold_models
  }
  model
}
