.ClusterBaseReference <- function(model, quantiles = 1000L) {
  parameters <- .ClusterProjectionParameters(model)
  reference <- if (parameters$som) model$ModelInfo_SOM$ProjectionReference else
    model[[.ClusterNativeInfo(model)]]$ProjectionReference
  scores <- if (parameters$som) model$DataWithClusters$SOM_Distance_CrossFit else reference$crossfit$Score
  if (is.null(scores)) stop("Cross-fitted calibration is required; refit the full model before export.", call. = FALSE)
  settings <- parameters$settings
  residual_reference <- if (parameters$som && !is.null(reference$crossfit$residuals)) {
    residuals <- reference$crossfit$residuals
    lapply(stats::setNames(parameters$variables, parameters$variables), function(v)
      .ClusterQuantileReference(residuals[[paste0("Resid_", v)]]^2, quantiles))
  } else NULL
  list(mask = character(), observed = parameters$variables, parameters = parameters,
    reference = .ClusterQuantileReference(scores, quantiles,
      settings$unusual_alpha %||% .01, settings$outlier_alpha %||% .001),
    benchmark_reference = if (parameters$som) .ClusterQuantileReference(
      model$DataWithClusters$SOM_Distance_Training, quantiles) else NULL,
    moments = reference$score_moments, residual_reference = residual_reference, scoring_version = 1L,
    group_reference = if (parameters$som) .ClusterGroupReference(scores, model$DataWithClusters$SOM_Node, parameters) else NULL,
    cluster_profiles = if (parameters$som) reference$cluster_profiles else NULL,
    cluster_proportions = prop.table(table(model$DataWithClusters$Cluster)),
    node_proportions = if (parameters$som) prop.table(table(model$DataWithClusters$SOM_Node)) else NULL,
    synthetic = .ClusterGetSynthetic(model),
    variable_ranges = if (parameters$som) .ClusterRanges(parameters, model$DataWithClusters) else NULL)
}

.ClusterExportRecovery <- function(check, suppress_counts = FALSE) {
  if (is.null(check)) return(NULL)
  out <- check[c("overall", "by_cluster", "confusion", "verdict", "threshold", "calibration_source", "synthetic_baseline")]
  if (suppress_counts) {
    out$overall[c("N", "PairedN")] <- NULL
    out$by_cluster$N <- NULL
    totals <- rowSums(out$confusion)
    out$confusion <- 100 * out$confusion / ifelse(totals > 0, totals, NA_real_)
    out$confusion_policy <- "Within-full-cluster percentages; counts suppressed."
  }
  out
}

.ClusterExportCache <- function(cache, quantiles, min_cell, suppress_counts) {
  out <- cache[c("mask", "observed", "parameters", "moments", "reference", "residual_reference",
    "mask_check", "scoring_version", "fold_models", "structure", "cluster_proportions", "node_proportions",
    "group_reference", "cluster_profiles", "source_signature", "benchmark_reference", "calibration_source", "categorical_tail_transport")]
  check <- out$mask_check
  if (!is.null(check) && ((!is.null(check$by_cluster$N) && any(check$by_cluster$N < min_cell)) ||
      any(check$confusion < min_cell))) warning("Small cells in masked recovery summaries (< ", min_cell,
        "); aggregate summaries can disclose training information.", call. = FALSE)
  out$mask_check <- .ClusterExportRecovery(check, suppress_counts)
  out$reference <- .ClusterRegridReference(out$reference, quantiles)
  out$benchmark_reference <- .ClusterRegridReference(out$benchmark_reference, quantiles)
  out$residual_reference <- lapply(out$residual_reference, .ClusterRegridReference, quantiles = quantiles)
  out
}

.ClusterRegridReference <- function(reference, quantiles) {
  if (is.null(reference) || length(reference$values) == quantiles) return(reference)
  index <- round(seq(1, length(reference$values), length.out = quantiles))
  for (name in c("values", "less", "at_most")) reference[[name]] <- reference[[name]][index]
  reference$probabilities <- seq(0, 1, length.out = quantiles)
  reference
}

#' Export a parameter-based clustering model for sharing
#'
#' @description Create a copy of a finalized cluster model that another
#' researcher can use to assign participants to the same clusters with
#' [Cluster_Project()]. The original model is unchanged.
#'
#' @section What is included in the shared model?:
#' | Included | Removed |
#' |:---|:---|
#' | Variables, factor levels and scoring information | Participant identifiers and training data |
#' | Parameters used to assign new participants | Individual assignments and residuals |
#' | Aggregate reference distributions and prepared masks | Original model fits and training plots |
#'
#' Pooling measurements from several participants can change assignments,
#' particularly near cluster boundaries. Review `Specification$sharing$sensitivity`
#' before sharing. Check category labels and small cell counts for sensitive
#' information. Removing training rows does not guarantee anonymity.
#'
#' @param model An original full finalized model with training rows. Existing
#'   shareable models cannot be re-exported: use the full model.
#'   Numeric models fitted to ordered factors retain level names and ranks for
#'   projection. Check the level names before sharing the model.
#' @param prepare_masks Optional list of character vectors naming variables to
#'   omit. Masks are prepared on the full model before training rows are removed.
#' @param reference_quantiles Number of empirical quantile knots per reference
#'   distribution (at least 2; default 1000). Novelty p-values interpolate ranks
#'   between knots; exact exported decision cutoffs are retained separately.
#' @param min_cell Warn for recovery confusion cells or cluster counts below
#'   this positive integer (default 10), including zero cells.
#' @param suppress_counts Suppress recovery counts and export within-cluster
#'   confusion percentages instead. This does not provide formal privacy.
#' @param sparse_min Minimum distinct-person support for exported SOM codes,
#'   native HDBSCAN exemplars, pooled medoids and synthetic summaries
#'   (default 5), independent of `min_cell`, which controls aggregate warnings.
#' @param sparse_nodes `"shrink"` replaces occupied nodes with fewer than
#'   `sparse_min` people, or codes coinciding with one person's profile, by
#'   averages of at least `sparse_min` nearest training profiles. This applies to
#'   every exported codebook. Labels stay fixed. `"warn"` retains codes with a
#'   disclosure warning, so exact projections can be compared explicitly.
#' @param medoids `"pooled"` (default) replaces native hierarchical and Gower
#'   medoids with nearest-member means/modes supported by `sparse_min` people.
#'   `"keep"` warns and exempts only exact medoid coordinates from the scan.
#' @param allow_individual_values Logical; default FALSE errors on privacy-scan
#'   findings. TRUE also skips collision-only pooling repairs and warns instead;
#'   minimum aggregate support is still required.
#' @details
#' The fitted input retains its training data. Only the exported copy removes
#' training rows, identifiers, fitted engines and training plots. Synthetic
#' summaries are pooled to at least max(5, sparse_min) people, including sparse node groups;
#' they enable unforeseen missing-variable patterns after serialization.
#' Numeric generation is Gaussian on training scaling; categorical generation
#' uses class-conditional item probabilities. See [cluster-projection-diagnostics] for the
#' Gower independence and HDBSCAN noise approximations.
#'
#' `Specification$sharing$sensitivity` contains aggregate comparisons of full
#' and exported codebooks on training and synthetic people: cluster agreement,
#' mean ARI, boundary changes, absolute NoveltyP-shift quantiles, signed change
#' in the NoveltyP <= 0.01 share, and changes by shrunk node. Both scorers use
#' their own recalibrated novelty references for actual-output shifts. Separate
#' `CommonNovelty*` fields use the original reference to isolate prototype changes.
#' Native HDBSCAN also reports noise and support changes.
#'
#' Native HDBSCAN exports pooled non-noise exemplars and drops unused noise
#' cores. Seeded groups are merged to `sparse_min` distinct people. Rare labels
#' borrow nearest people from another cluster, retaining their label and warning;
#' donor support may overlap. Native medoids use means/modes of nearest members.
#' Scorers and prepared references are recalibrated before rows are stripped;
#' no clustering engine is refitted. HDBSCAN support is calibrated using
#' leave-one-person-out pooled distances to correct each contributor's pull
#' toward its exemplar. Intermediate fold scorers are not exported.
#' SOM range endpoints are extrema of sorted-group means, so exported range
#' flags describe a pooled training envelope, not the exact observed extrema.
#'
#' The final recursive scan flags vectors matching one training person on at
#' least two aligned coordinates (all coordinates for a one-variable profile)
#' within 1e-10. Single values are flagged only when unique to one training
#' person; common single-value coincidences are allowed. Structural metadata
#' and categorical labels are excepted. Training-sized objects are rejected,
#' including objects inside structural attributes.
#' Known raw/scaled measurement vectors are checked in their coordinate space;
#' full-width vectors with absent or unrecognized coordinate names use training
#' variable order; unknown partial vectors are checked conservatively.
#'
#' This is **not anonymization** or a formal privacy guarantee: aggregates,
#' small cells and category labels can still disclose information. Only the
#' exported copy changes; input models and cluster numbers are unchanged.
#' @return A model with class `c("ShareableClusterModel", class(model))`.
#' @export
#' @seealso [Cluster_Project()],
#'   [Cluster_PrepareMask()],
#'   [Cluster_PlotMaskRecovery()]
Cluster_CreateShareableModel <- function(model, prepare_masks = NULL, reference_quantiles = 1000L,
    min_cell = 10L, suppress_counts = FALSE, sparse_nodes = c("shrink", "warn"), sparse_min = 5L,
    medoids = c("pooled", "keep"), allow_individual_values = FALSE) {
  if (inherits(model, "ShareableClusterModel") || !is.null(model$ProjectionParameters) || is.null(model$DataWithClusters))
    stop("Cluster_CreateShareableModel() requires the original full model with training rows; existing shareable models cannot be re-exported.", call. = FALSE)
  sparse_nodes <- match.arg(sparse_nodes)
  medoids <- match.arg(medoids)
  for (name in c("reference_quantiles", "min_cell", "sparse_min")) {
    value <- get(name)
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value != floor(value) ||
        value < if (name == "reference_quantiles") 2L else 1L)
      stop(name, " must be a valid positive integer.", call. = FALSE)
  }
  for (name in c("suppress_counts", "allow_individual_values")) {
    value <- get(name)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) stop(name, " must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(prepare_masks) && !is.list(prepare_masks)) stop("prepare_masks must be a list of character vectors.", call. = FALSE)
  for (mask in prepare_masks) model <- Cluster_PrepareMask(model, mask)
  if (nrow(model$DataWithClusters) < sparse_min) stop("Fewer than sparse_min training people: safe export is impossible.", call. = FALSE)
  cluster_sizes <- table(model$DataWithClusters$Cluster[model$DataWithClusters$Cluster > 0L])
  if (any(cluster_sizes < min_cell)) warning("Small training clusters (< ", min_cell,
    "); aggregates can still disclose training information.", call. = FALSE)
  ordinal_maps <- model$Specification$OrdinalScores
  model$DataWithClusters <- .ApplyOrdinalMaps(model$DataWithClusters, ordinal_maps)
  parameters <- .ClusterProjectionParameters(model)
  seed_export <- as.integer((as.double(parameters$seed %||% 23492L) + 39019) %% .Machine$integer.max)
  synthetic <- .ClusterExportSynthetic(model, sparse_min, allow_individual_values)
  if (is.null(synthetic)) stop("Export requires safe pooled synthetic summaries.", call. = FALSE)
  reference <- .ClusterBaseReference(model, reference_quantiles)
  reference$synthetic <- synthetic
  out <- list(vars_used = parameters$variables, ClusterVariableName = parameters$ClusterVariableName,
    ProjectionParameters = parameters, ProjectionReference = reference,
    Specification = list(method = sub("^Pipeline_", "", parameters$pipeline), seed = parameters$seed,
      seeds = parameters$seeds, selected = parameters$selected, variable_labels = parameters$labels,
      projection = parameters$settings,
      sharing = list(reference_quantiles = as.integer(reference_quantiles), min_cell = as.integer(min_cell),
        sparse_min = as.integer(sparse_min), suppress_counts = suppress_counts, medoids = medoids,
        allow_individual_values = allow_individual_values, seed_export = seed_export,
        exemplars = "Pooled summaries of distinct training people; aggregates are not a formal privacy guarantee.",
        noise_exemplars = "Dropped: the frozen nearest-core rule uses only non-noise exemplars.")),
    MaskedProjectionCache = list())
  if (length(ordinal_maps)) out$Specification$OrdinalLevels <- lapply(ordinal_maps, names)
  native_pooled <- !parameters$som && (!is.null(parameters$cores) || (!is.null(parameters$medoids) && medoids == "pooled"))
  if (!is.null(parameters$medoids) && medoids == "keep")
    warning("medoids = 'keep' retains exact individual medoid coordinates; only medoid paths are exempt from the privacy guard.", call. = FALSE)
  class(out) <- unique(c("ShareableClusterModel", class(model)))
  if (parameters$som) {
    stored <- model$ModelInfo_SOM$ProjectionReference
    out$ProjectionParameters$node_model <- NULL
    out$ProjectionReference$parameters$node_model <- NULL
    out$FoldScorers <- lapply(stored$crossfit$codebooks, function(x) list(codes = x))
    out <- .ClusterProtectSparseNodes(out, model, parameters, sparse_min, sparse_nodes)
    if (sparse_nodes == "shrink") out <- .ClusterExportRepairSOM(out, model, sparse_min, allow_individual_values)
    out$StructureReference <- stored$structure
    if (!is.null(out$StructureReference)) out$StructureReference$no_shift$M <- NULL
    calibration_model <- model
    calibration_model$ProjectionParameters <- out$ProjectionParameters
    calibration_model$ModelInfo_SOM$ProjectionReference$crossfit$codebooks <- lapply(out$FoldScorers, `[[`, "codes")
    changed <- !identical(out$ProjectionParameters$codes, parameters$codes) ||
      !identical(lapply(out$FoldScorers, `[[`, "codes"), stored$crossfit$codebooks)
    Build <- function(mask) {
      if (!changed && length(mask)) return(model$MaskedProjectionCache[[.ClusterMaskKey(mask)]])
      .WithClusterSeed(seed_export, .ClusterMaskedReference(calibration_model, mask, reference_quantiles = reference_quantiles))
    }
    if (changed) {
      base <- Build(character())
      out$ProjectionParameters <- base$parameters
      for (name in c("parameters", "moments", "reference", "residual_reference", "group_reference", "cluster_profiles", "cluster_proportions", "node_proportions"))
        out$ProjectionReference[name] <- list(base[[name]])
      out$ProjectionReference$benchmark_reference <- .ClusterQuantileReference(
        .ClusterParameterScore(out$ProjectionParameters, model$DataWithClusters)$main, reference_quantiles)
    }
    out$ProjectionReference$variable_ranges <- .ClusterExportRanges(parameters, model$DataWithClusters, sparse_min, allow_individual_values)
    out$Specification$sharing$range_policy <- "Bounds are extrema of pooled group means, not individual training extrema."
  } else if (native_pooled) {
    pooled <- .ClusterExportPoolParameters(parameters, model$DataWithClusters, sparse_min, seed_export, medoids, allow_individual_values)
    stored <- model[[.ClusterNativeInfo(model)]]$ProjectionReference
    fold_pooled <- lapply(seq_along(stored$fold_models), function(j) {
      rows <- which(!is.na(stored$crossfit$Fold) & stored$crossfit$Fold != j)
      .ClusterExportPoolParameters(stored$fold_models[[j]], model$DataWithClusters[rows, , drop = FALSE],
        sparse_min, seed_export + j, medoids, allow_individual_values)
    })
    Build <- function(mask) .WithClusterSeed(seed_export,
      .ClusterExportNativeReference(model, pooled, fold_pooled, mask, reference_quantiles, sparse_min))
    base <- Build(character())
    for (name in c("parameters", "moments", "reference", "cluster_proportions"))
      out$ProjectionReference[name] <- list(base[[name]])
    out$ProjectionParameters <- base$parameters
  } else Build <- function(mask) model$MaskedProjectionCache[[.ClusterMaskKey(mask)]]
  out$ProjectionReference$parameters <- out$ProjectionParameters
  out$Specification$projection <- out$ProjectionParameters$settings
  for (key in names(model$MaskedProjectionCache)) {
    cache <- Build(model$MaskedProjectionCache[[key]]$mask)
    cache$parameters$node_model <- NULL
    cache$fold_models <- NULL
    cache$calibration_source <- "prepared"
    cache$mask_check$calibration_source <- "prepared"
    cache$source_signature <- digest::digest(out$ProjectionParameters, algo = "xxhash64")
    out$MaskedProjectionCache[[key]] <- .ClusterExportCache(cache, reference_quantiles, min_cell, suppress_counts)
  }
  out$FoldScorers <- NULL
  out$Specification$sharing$sensitivity <- .ClusterShareSensitivity(model, out)
  out$Specification$sharing$audit <- .ClusterExportAudit(out, model, allow_individual_values, medoids)
  message(.ClusterSensitivitySentence(out$Specification$sharing$sensitivity))
  out
}

# SOM codes reached by few people can sit on one person's z-scores. Every
# exported codebook ("codes" matrices, including fold codebooks) is checked
# against the training z-scores before those rows are dropped.
.ClusterProtectSparseNodes <- function(out, model, parameters, sparse_min, action) {
  vars <- parameters$variables
  z <- if (identical(parameters$scaling_type, "PreZScored")) {
    as.data.frame(.SOMTrainingMatrix(model))
  } else {
    model$ZScoreObject$ZScores %||% model$Specification$preprocessing$ZScoreObject$ZScores
  }
  zvars <- model$ZScoreVars %||% paste0("Z_", vars)
  if (!is.null(z) && !all(vars %in% names(z)) && length(zvars) == length(vars) && all(zvars %in% names(z)))
    z <- stats::setNames(z[, zvars, drop = FALSE], vars)
  if (is.null(z) || !all(vars %in% names(z))) {
    warning("Training z-scores unavailable; sparse SOM nodes could not be checked.", call. = FALSE)
    return(out)
  }
  z <- as.matrix(z[, vars, drop = FALSE]); z <- z[stats::complete.cases(z), , drop = FALSE]
  k <- min(as.integer(sparse_min), nrow(z))
  tol <- 1e-6 * max(1, stats::sd(as.vector(z)))
  n_flagged <- 0L; n_books <- 0L
  fix <- function(codes) {
    if (!is.matrix(codes) || !is.numeric(codes) || ncol(codes) != length(vars)) return(codes)
    d <- outer(rowSums(codes^2), rowSums(z^2), "+") - 2 * codes %*% t(z)
    d[d < 0] <- 0
    occupancy <- tabulate(max.col(-t(d), ties.method = "first"), nbins = nrow(codes))
    nearest <- sqrt(apply(d, 1L, min))
    flagged <- which(occupancy < sparse_min | nearest < tol)
    if (!length(flagged)) return(codes)
    n_flagged <<- n_flagged + length(flagged); n_books <<- n_books + 1L
    if (action == "shrink") for (j in flagged) {
      idx <- order(d[j, ])[seq_len(k)]
      codes[j, ] <- colMeans(z[idx, , drop = FALSE])
      while (any(sqrt(rowSums(sweep(z, 2L, codes[j, ], "-")^2)) < tol) && length(idx) < nrow(z)) {
        idx <- order(d[j, ])[seq_len(length(idx) + 1L)]
        codes[j, ] <- colMeans(z[idx, , drop = FALSE])
      }
      if (any(sqrt(rowSums(sweep(z, 2L, codes[j, ], "-")^2)) < tol))
        stop("Cannot safely shrink a SOM code away from individual profiles; training profiles are degenerate.", call. = FALSE)
    }
    codes
  }
  walk <- function(x, canonical = NULL) {
    if (!is.list(x) || is.data.frame(x)) return(x)
    if (is.matrix(x$codes) && ncol(x$codes) == length(vars)) {
      x$codes <- fix(x$codes)
      canonical <- x$codes
    }
    for (i in seq_along(x)) {
      if (is.null(x[[i]]) || identical(names(x)[i], "codes")) next
      name <- names(x)[i]
      value <- x[[i]]
      if (!is.null(canonical) && length(name) == 1L && name %in% c("cores", "medoids", "centers") &&
          is.matrix(value) && ncol(value) == length(vars) && nrow(value)) {
        # Node-clustering metadata can duplicate codebook rows. Keeping the
        # original copies would undo the profile protection of the main book.
        distances <- outer(rowSums(value^2), rowSums(parameters$codes^2), "+") -
          2 * value %*% t(parameters$codes)
        nearest <- max.col(-distances, ties.method = "first")
        matched <- distances[cbind(seq_len(nrow(value)), nearest)] < tol^2
        value[matched, ] <- canonical[nearest[matched], , drop = FALSE]
        x[i] <- list(value)
      } else x[i] <- list(walk(value, canonical))
    }
    x
  }
  out <- walk(out)
  if (n_flagged > 0L) {
    msg <- paste0(n_flagged, " sparse SOM node code(s) across ", n_books,
      " codebook(s) had fewer than ", sparse_min, " training people or sat on one person's profile")
    if (action == "shrink") message(msg, "; replaced with the mean of the ", k,
      " nearest training profiles. Projections near these nodes can differ slightly from the full model.")
    else warning(msg, "; codes were kept exactly and may disclose individual profiles.", call. = FALSE)
  }
  out$Specification$sharing$sparse_nodes <- list(action = action, flagged = n_flagged, min_people = k)
  out
}

.ClusterParameterProjection <- function(model, data, mask = character(), mask_recovery_threshold = .8,
    unusual_alpha = .01, outlier_alpha = .001, seed = 23492L, structure_test = TRUE,
    structure_n_perm = 2000L, ClusterVariableName = NULL, group_screen_alpha = .05,
    novel_group_min_n = 10L, novel_group_min_screens = 2L, novel_group_min_overlap = .5,
    benchmark_resamples = 500L, seed_benchmark = 23492L, seed_novelty = 23492L) {
  if (!is.numeric(mask_recovery_threshold) || length(mask_recovery_threshold) != 1L ||
      !is.finite(mask_recovery_threshold) || mask_recovery_threshold < 0 || mask_recovery_threshold > 1)
    stop("mask_recovery_threshold must be a finite number between zero and one.", call. = FALSE)
  base_reference <- model$ProjectionReference %||% .ClusterBaseReference(model)
  if (length(mask)) {
    key <- .ClusterMaskKey(mask)
    cached <- .ClusterResolveCalibration(model, mask)
    model$MaskedProjectionCache[[key]] <- cached
  } else cached <- base_reference
  parameters <- cached$parameters
  ClusterVariableName <- ClusterVariableName %||% parameters$ClusterVariableName %||% "Cluster"
  observed <- cached$observed
  reference <- cached$reference
  policy <- .SOMDistancePolicy(reference$n, unusual_alpha, outlier_alpha, inform = FALSE)
  if (inherits(model, "ShareableClusterModel") &&
      (!identical(policy$unusual_cutoff, reference$policy$unusual_cutoff) ||
       !identical(policy$outlier_cutoff, reference$policy$outlier_cutoff)))
    stop("Exact cutoffs for these significance thresholds were not exported. Set the thresholds on the full model and re-export with Cluster_CreateShareableModel().", call. = FALSE)
  scored <- .ClusterParameterScore(parameters, data, observed)
  score <- .ClusterMaskedScores(scored, cached$moments)
  p <- .ClusterReferenceP(score, reference)
  # Classification uses exact saved boundaries, not interpolated p-values.
  exact_p <- p
  if (identical(policy$unusual_cutoff, reference$policy$unusual_cutoff) &&
      identical(policy$outlier_cutoff, reference$policy$outlier_cutoff)) {
    outlier <- score > reference$boundaries[["outlier"]]
    unusual <- score > reference$boundaries[["unusual"]]
    exact_p <- ifelse(is.finite(score), ifelse(outlier, policy$outlier_cutoff,
      ifelse(unusual, policy$unusual_cutoff, 1)), NA_real_)
  }
  df_People <- .AddClusterRowID(data, "data")
  df_People$Cluster <- scored$cluster
  df_People$NoveltyP <- exact_p
  df_People$Flag_BoundaryParticipant <- scored$boundary
  df_People$Flag_NewGroupMember <- ifelse(is.na(scored$cluster), NA, FALSE)
  if (parameters$som) {
    df_People$SOM_Node <- scored$node
    df_People$SOM_Distance <- scored$main
    df_People$Cluster_Hard <- parameters$nodes$Cluster[scored$node]
    df_People$NodeCluster <- df_People$Cluster_Hard
    df_People$NodeN <- parameters$nodes$NodeN[scored$node]
    df_People$Flag_OnePersonNode <- df_People$NodeN == 1L
    df_People$Flag_BeyondTraining <- ifelse(is.finite(score), score > reference$maximum, NA)
    if (!parameters$probabilistic) df_People$MembershipProbability <- rep(NA_real_, nrow(df_People))
    if (parameters$probabilistic) {
      columns <- grep("^NodeProb_[0-9]+$", names(parameters$nodes), value = TRUE)
      for (column in columns) df_People[[column]] <- parameters$nodes[[column]][scored$node]
      for (j in seq_along(columns)) df_People[[paste0("SoftProb_", j)]] <- rep(NA_real_, nrow(df_People))
      df_People$NodeProbMax <- parameters$nodes$NodeProbMax[scored$node]
      df_People$NodeUncertainty <- parameters$nodes$NodeUncertainty[scored$node]
      df_People$Cluster_Soft <- rep(NA_integer_, nrow(df_People))
      df_People$SoftMargin <- df_People$SoftEntropy <- rep(NA_real_, nrow(df_People))
      df_People$Flag_NodeDisagreement <- df_People$Cluster != df_People$NodeCluster
    }
  } else df_People$SOM_Node <- ifelse(is.na(scored$cluster), NA_integer_, 1L)
  if (!is.null(scored$probability)) {
    probability <- scored$probability
    for (j in seq_len(ncol(probability))) df_People[[paste0("Prob_", j)]] <- probability[, j]
    df_People$MembershipProbability <- df_People$Margin <- df_People$Entropy <- rep(NA_real_, nrow(df_People))
    valid_probability <- rowSums(!is.finite(probability)) == 0L
    if (any(valid_probability)) {
      p_valid <- probability[valid_probability, , drop = FALSE]
      df_People$MembershipProbability[valid_probability] <- apply(p_valid, 1L, max)
      sorted <- t(apply(p_valid, 1L, sort, decreasing = TRUE))
      df_People$Margin[valid_probability] <- if (ncol(probability) > 1L) sorted[, 1L] - sorted[, 2L] else sorted[, 1L]
      df_People$Entropy[valid_probability] <- if (ncol(probability) > 1L) -rowSums(p_valid *
        log(pmax(p_valid, .Machine$double.eps))) / log(ncol(probability)) else 0
    }
    margin <- df_People$Margin < (parameters$settings$boundary_margin_threshold %||% .2)
    entropy <- df_People$Entropy > (parameters$settings$boundary_entropy_threshold %||% .6)
    df_People$BoundaryReason <- as.character(ifelse(margin & entropy, "both", ifelse(margin,
      "low_margin", ifelse(entropy, "high_entropy", NA_character_))))
    if (parameters$som && !is.null(scored$soft)) {
      valid <- scored$valid
      df_People$Cluster_Soft <- rep(NA_integer_, nrow(df_People))
      df_People$Cluster_Soft[valid] <- scored$soft$cluster
      df_People$SoftMargin <- df_People$SoftEntropy <- rep(NA_real_, nrow(df_People))
      df_People$SoftMargin[valid] <- scored$soft$margin
      df_People$SoftEntropy[valid] <- scored$soft$entropy
      df_People$BoundaryReason <- NA_character_
      df_People$BoundaryReason[valid] <- scored$soft$reason
      for (j in seq_len(ncol(scored$soft$probability))) {
        df_People[[paste0("SoftProb_", j)]] <- NA_real_
        df_People[[paste0("SoftProb_", j)]][valid] <- scored$soft$probability[, j]
      }
      columns <- grep("^NodeProb_[0-9]+$", names(parameters$nodes), value = TRUE)
      for (column in columns) df_People[[column]] <- parameters$nodes[[column]][scored$node]
      df_People$NodeProbMax <- parameters$nodes$NodeProbMax[scored$node]
      df_People$NodeUncertainty <- parameters$nodes$NodeUncertainty[scored$node]
      df_People$Flag_NodeDisagreement <- df_People$Cluster != df_People$NodeCluster
    }
  }
  if (parameters$som && parameters$probabilistic) df_People <-
    .SOMReportedProbability(df_People, parameters$settings$assignment %||% "hard")
  if (!parameters$som) {
    distance_name <- if (!is.null(parameters$gaussian)) "MahalanobisDistance" else
      if (!is.null(parameters$centers)) "DistanceToCentroid" else
        if (!is.null(parameters$cores)) "NearestCoreDistance" else "DistanceToMedoid"
    if (is.null(parameters$lca)) df_People[[distance_name]] <- scored$distance
  }
  groups <- NULL
  if (parameters$som && !is.null(cached$group_reference)) {
    df_Group <- df_People
    df_Group$NoveltyP <- p
    df_Group$.ScreenScore <- score
    group_object <- list(ModelInfo_SOM = list(som_codes = parameters$codes[, match(observed, parameters$variables), drop = FALSE],
      som_model = list(grid = parameters$grid), ProjectionReference = list(cluster_profiles = cached$cluster_profiles)),
      ModelFit = list(node = parameters$nodes))
    x <- .ClusterObservedMatrix(parameters, data, observed)[scored$valid, , drop = FALSE]
    groups <- .SOMScreenGroups(df_Group, x, scored$valid, group_object,
      cached$group_reference, group_screen_alpha, 0, novel_group_min_n,
      novel_group_min_screens, novel_group_min_overlap)
    members <- unlist(groups$groups$Members[groups$groups$Candidate])
    df_People$Flag_NewGroupMember <- ifelse(is.na(scored$cluster), NA, df_People$.row_id %in% members)
  }
  df_People <- .SOMPersonFit(df_People, policy, parameters$probabilistic)
  df_People$NoveltyP <- p
  if (!parameters$som) df_People$SOM_Node <- NULL
  check <- if (length(mask)) .ClusterRecoveryThreshold(cached$mask_check, mask_recovery_threshold,
    mask, parameters$labels) else NULL
  unreliable <- if (is.null(check)) integer() else check$by_cluster$Cluster[!check$by_cluster$Recovered]
  df_People$Flag_UnreliableCluster <- ifelse(is.na(scored$cluster) | scored$cluster == 0L, NA,
    scored$cluster %in% unreliable)
  if (!is.null(ClusterVariableName) && ClusterVariableName != "Cluster") df_People[[ClusterVariableName]] <- scored$cluster
  specification <- list(method = sub("^Pipeline_", "", parameters$pipeline), seed = seed,
    seeds = parameters$seeds, selected = parameters$selected, variable_labels = parameters$labels,
    projection = utils::modifyList(parameters$settings, list(masked_variables = mask,
      observed_variables = observed, mask_recovery_threshold = mask_recovery_threshold,
      calibration_source = cached$calibration_source %||% "training_rows", distance_fit = policy)))
  verdict <- if (length(mask)) check$verdict else "Projection uses all training variables."
  fit <- list(mask_check = check, cohort_verdict = verdict, groups = groups,
    fit_table = .ClusterPersonFitTable(df_People),
    policy = list(reference = reference$approximation, assignment = parameters$pipeline), plots = list())
  fit$cohort_shift <- .ClusterSummaryShift(score, cached, seed_benchmark, benchmark_resamples,
    df_People, group_screen_alpha, seed_novelty)
  if (!is.null(scored$residual)) {
    fit$residuals <- as.data.frame(scored$residual)
    names(fit$residuals) <- paste0("Resid_", names(fit$residuals))
    fit$variable_drift <- dplyr::bind_rows(lapply(parameters$variables, function(v) {
      masked <- v %in% mask
      values <- if (!masked) scored$residual[, v]^2 else NA_real_
      tibble::tibble(Variable = v, Label = unname(parameters$labels[v]),
        MeanSquaredResidual = if (any(is.finite(values))) mean(values, na.rm = TRUE) else NA_real_,
        Note = if (masked) "Masked: not measured in projection." else NA_character_)
    }))
  }
  if (parameters$som && identical(parameters$pipeline, "Pipeline_SOM_MClust") && isTRUE(structure_test)) {
    fit$structure <- .ClusterParameterStructure(model, parameters, data, observed, scored,
      structure_n_perm, seed, cached)
  }
  if (!is.null(fit$structure)) fit$cohort_shift <- dplyr::bind_rows(fit$cohort_shift,
    tibble::tibble(Test = "Marker structure", Note = fit$structure$verdict))
  out <- list(vars_used = parameters$variables, ClusterVariableName = ClusterVariableName,
    DataWithClusters = df_People, Specification = specification, ProjectionParameters = base_reference$parameters,
    ProjectionReference = base_reference, StructureReference = model$StructureReference %||%
      model$ModelInfo_SOM$ProjectionReference$structure,
    MaskedProjectionCache = lapply(model$MaskedProjectionCache, function(x) {
      x$recovery_assignments <- NULL
      x
    }), ProjectionFit = fit)
  out$ProjectionReference$recovery_assignments <- NULL
  out$ProjectionFit$summary <- .ClusterProjectionSnapshot(out)
  out$ProjectionFit$plots$projection_fit_class_bar <- .ClusterFitClassPlot(df_People$FitClass)
  if (parameters$som) out$ProjectionFit$plots$som_grid_map <-
    .ClusterReferenceSOMMap(df_People, parameters$grid$pts)
  projection_classes <- c(Pipeline_MClust = "Project_Mclust", Pipeline_KMeans = "Project_KMeans",
    Pipeline_Hierarchical = "Project_Hierarchical", Pipeline_HDBSCAN = "Project_HDBSCAN",
    Pipeline_Gower_PAM = "Project_GowerPAM", Pipeline_LatentClass = "Project_LatentClass",
    Pipeline_MCA_MClust = "Project_MCAMclust", Pipeline_PCA_MClust = "Project_PCAMclust",
    Pipeline_PCA_KMeans = "Project_PCAKMeans", Pipeline_SOM_MClust = "Project_SOMClust",
    Pipeline_SOM_KMeans = "Project_SOM_KMeans", Pipeline_SOM_Hierarchical = "Project_SOM_Hierarchical",
    Pipeline_SOM_HDBSCAN = "Project_SOMHDBSCAN")
  class(out) <- unique(c("ParameterClusterProjection", unname(projection_classes[parameters$pipeline]),
    if (parameters$som) "Project_SOMClust",
    if (inherits(model, "ShareableClusterModel")) "ShareableClusterModel", parameters$pipeline, "list"))
  out
}

.ClusterTrainingFreeProjection <- function(out, source) {
  parameters <- .ClusterProjectionParameters(source)
  out$ProjectionParameters <- parameters
  out$ProjectionReference <- .ClusterBaseReference(source)
  out$StructureReference <- source$ModelInfo_SOM$ProjectionReference$structure
  out$MaskedProjectionCache <- lapply(source$MaskedProjectionCache, function(cache) {
    cache$recovery_assignments <- NULL
    cache
  })
  for (name in grep("^ModelInfo", names(out), value = TRUE)) out[[name]] <- NULL
  out$ZScoreObject <- .ClusterScalingParameters(out$ZScoreObject)
  out$PCA <- out$MCA <- out$Stability <- out$plots <- NULL
  out$Specification <- out$Specification[intersect(c("method", "seed", "seeds", "selected",
    "variable_labels", "projection"), names(out$Specification))]
  out$Specification$preprocessing <- list(Scaling = parameters$scaling_type,
    ZScoreObject = parameters$scaling, PCA = parameters$pca, MCA = parameters$mca)
  # Existing projection tables describe the new cohort or aggregate training
  # diagnostics. Rebuild graphics outside the original worker frame: ggplot
  # quosures can otherwise retain that frame, including its training model.
  widgets <- out$ProjectionFit$plots[intersect(c("Circular", "Line", "Cloud"), names(out$ProjectionFit$plots))]
  separation <- out$ProjectionFit$plots$separation_map
  qq_data <- out$ProjectionFit$plots$training_vs_projected_distance_qq$data
  out$ProjectionFit$plots <- c(list(projection_fit_class_bar = .ClusterFitClassPlot(out$DataWithClusters$FitClass),
    novelty_p_hist = .SOMNoveltyPPlot(out$DataWithClusters$NoveltyP,
      out$Specification$projection$outlier_alpha %||% .001)), widgets)
  if (parameters$som) out$ProjectionFit$plots$training_vs_projected_distance_density <-
    .ClusterReferenceDensity(out$ProjectionReference$reference, out$DataWithClusters$SOM_Distance)
  if (parameters$som) out$ProjectionFit$plots$som_grid_map <-
    .ClusterReferenceSOMMap(out$DataWithClusters, parameters$grid$pts)
  if (is.data.frame(qq_data) && ncol(qq_data) >= 2L)
    out$ProjectionFit$plots$training_vs_projected_distance_qq <- .ClusterReferenceQQ(qq_data)
  if (!is.null(out$ProjectionFit$variable_drift))
    out$ProjectionFit$plots$variable_drift <- .ClusterReferenceDrift(out$ProjectionFit$variable_drift)
  if (!is.null(separation) && is.data.frame(separation$data)) {
    columns <- c("ReviewDimension1", "ReviewDimension2", "Cluster")
    if (all(columns %in% names(separation$data))) {
      df_Coordinates <- as.data.frame(separation$data[, columns, drop = FALSE])
      rownames(df_Coordinates) <- NULL
      centers <- NULL
      for (layer in separation$layers) if (is.data.frame(layer$data) &&
          all(columns[1:2] %in% names(layer$data))) {
        centers <- as.data.frame(layer$data[, columns[1:2], drop = FALSE])
        rownames(centers) <- NULL
      }
      out$ProjectionFit$plots$separation_map <- .ClusterReferenceMap(df_Coordinates, centers,
        separation$labels$title, separation$labels$x, separation$labels$y)
    }
  }
  if (any(is.finite(out$DataWithClusters$MembershipProbability)))
    out$ProjectionFit$plots$individual_ProbAssignedDensity <- .SOMAssignedProbabilityPlot(
      out$DataWithClusters[is.finite(out$DataWithClusters$MembershipProbability), , drop = FALSE])
  if (!is.null(out$ProjectionFit$centroid_fit)) out$ProjectionFit$centroid_fit$plots <- NULL
  if (!is.null(out$ProjectionFit$groups)) out$ProjectionFit$groups$plots <- NULL
  if (parameters$som) out$ProjectionFit$plots <- c(out$ProjectionFit$plots, .SOMMapStaticPlots(out))
  out
}

.ClusterReferenceMap <- function(data, centers, title, xlab, ylab) {
  Cluster_PlotMap(data, "ReviewDimension1", "ReviewDimension2", "Cluster", centroids = centers,
    title = title, xlab = xlab, ylab = ylab)
}

.ClusterReferenceSOMMap <- function(people, points) {
  mapped <- !is.na(people$SOM_Node)
  if (!any(mapped)) return(NULL)
  df_Plot <- data.frame(SOM_X = points[people$SOM_Node[mapped], 1L],
    SOM_Y = points[people$SOM_Node[mapped], 2L], Cluster = people$Cluster[mapped])
  Cluster_PlotMap(df_Plot, "SOM_X", "SOM_Y", "Cluster", title = "Projected cases on the frozen SOM grid",
    xlab = "SOM x", ylab = "SOM y") + ggplot2::geom_jitter(width = .12, height = .12, alpha = .65)
}

.ClusterReferenceQQ <- function(data) {
  df_Plot <- data.frame(Training = data[[1L]], Projected = data[[2L]])
  ggplot2::ggplot(df_Plot, ggplot2::aes(x = .data$Training, y = .data$Projected)) +
    ggplot2::geom_point() + ggplot2::geom_abline(slope = 1, intercept = 0) + ggplot2::theme_bw() +
    ggplot2::labs(x = "Training SOM distance quantile", y = "Projected SOM distance quantile")
}

.ClusterReferenceDrift <- function(data) {
  columns <- intersect(c("MedianSqResidualRatio", "SqResidualRatio"), names(data))
  if (!length(columns)) return(NULL)
  df_Plot <- data.frame(Ratio = data[[columns[1L]]], Label = data$Label)
  ggplot2::ggplot(df_Plot, ggplot2::aes(x = .data$Ratio,
    y = stats::reorder(.data$Label, .data$Ratio))) +
    ggplot2::geom_col(na.rm = TRUE) + ggplot2::geom_vline(xintercept = 1, linetype = "dashed") +
    ggplot2::theme_bw() + ggplot2::labs(x = "Projected / training squared residual", y = NULL)
}

.ClusterReferenceDensity <- function(reference, projected) {
  projected <- projected[is.finite(projected)]
  df_Plot <- data.frame(Distance = c(reference$values, projected),
    Cohort = c(rep("Training quantiles", length(reference$values)), rep("Projected", length(projected))))
  plot <- ggplot2::ggplot(df_Plot, ggplot2::aes(x = .data$Distance, colour = .data$Cohort))
  plot <- if (length(projected) >= 2L) plot + ggplot2::geom_density(na.rm = TRUE) else
    plot + ggplot2::geom_density(data = df_Plot[df_Plot$Cohort == "Training quantiles", , drop = FALSE]) +
      ggplot2::geom_rug(data = df_Plot[df_Plot$Cohort == "Projected", , drop = FALSE])
  plot + ggplot2::theme_bw() +
    ggplot2::labs(title = sprintf("Distance to map: training (n=%d) vs projected (n=%d); quantile reference", reference$n, length(projected)),
      x = "Distance to map", y = "Density", colour = NULL)
}

.ClusterParameterStructure <- function(model, parameters, data, observed, scored, n_perm, seed, cached) {
  unavailable <- function(reason) list(verdict = reason, variables = observed,
    global = tibble::tibble(Statistic = NA_real_, P = NA_real_), policy = list(inference = "unavailable"))
  full <- is.null(model$ProjectionParameters) && !is.null(model$DataWithClusters)
  if (!full) .StructureTrainingUnavailable()
  if (length(observed) < 2L) return(unavailable("Structure not assessable: fewer than two observed variables."))
  x <- .ClusterObservedMatrix(parameters, data, observed)[scored$valid, , drop = FALSE]
  if (nrow(x) < 2L * length(observed) + 2L) return(unavailable("Structure not assessable: too few projected people."))
  if (full) {
    return(.SOMProjectStructure(model, x, scored$cluster[scored$valid], n_perm, seed, observed))
  }
  reference <- cached$structure %||% model$StructureReference
  if (is.null(reference$overall$cor) || nrow(reference$overall$cor) != length(observed))
    return(unavailable("Structure not assessable: no exported training network for this mask."))
  for (name in c("cor", "pcor")) dimnames(reference$overall[[name]]) <- list(observed, observed)
  reference$variables <- observed
  network <- .StructureNet(x, reference$control$method %||% "spearman")
  list(training = reference$overall, projected = network, no_shift = reference$no_shift,
    variables = observed, verdict = "Structure is descriptive only: permutation P values and new size-matched calibration need training rows.",
    policy = list(inference = "descriptive only", calibration_sizes = reference$no_shift[c("size_a", "size_b")]))
}

.ClusterReferenceValues <- function(reference) {
  # A temporary quadrature population from the exported quantile measure;
  # it carries no original row order, IDs or links to prototype membership.
  stats::approx(reference$probabilities, reference$values,
    xout = (seq_len(reference$n) - .5) / reference$n,
    method = "constant", f = 1, rule = 2L)$y
}

.ClusterSummaryLabels <- function(proportions, n) {
  if (!length(proportions)) return(rep(1L, n))
  expected <- as.numeric(proportions) * n
  counts <- floor(expected)
  remainder <- n - sum(counts)
  if (remainder > 0L) {
    index <- order(expected - counts, decreasing = TRUE)[seq_len(remainder)]
    counts[index] <- counts[index] + 1L
  }
  rep(as.integer(names(proportions)), counts)
}

.ClusterSummaryShift <- function(scores, cached, seed, resamples = 500L,
    people, group_screen_alpha = .05, seed_novelty = 23492L) {
  if (!is.numeric(resamples) || length(resamples) != 1L || !is.finite(resamples) ||
      resamples < 1 || resamples != floor(resamples)) stop("benchmark_resamples must be a positive integer.", call. = FALSE)
  valid <- is.finite(scores)
  scores <- scores[valid]
  reference <- cached$reference
  benchmark_reference <- cached$benchmark_reference %||% reference
  distance <- .ClusterReferenceValues(reference)
  benchmark_distance <- .ClusterReferenceValues(benchmark_reference)
  nodes <- .ClusterSummaryLabels(cached$node_proportions, length(benchmark_distance))
  clusters <- .ClusterSummaryLabels(cached$cluster_proportions, length(benchmark_distance))
  projected_nodes <- if (cached$parameters$som) people$SOM_Node[valid] else rep(1L, sum(valid))
  chance <- .SOMChanceRate(group_screen_alpha, reference$n)
  benchmark <- .SOMSizeMatchedBenchmark(benchmark_distance, nodes, clusters,
    length(scores), chance, resamples, seed, group_screen_alpha)
  out <- .SOMCohortShift(distance, scores, people$NoveltyP[valid], group_screen_alpha,
    nodes, projected_nodes, if (cached$parameters$som) nrow(cached$parameters$codes) else 1L,
    clusters, people$Cluster[valid], seed_novelty, benchmark)
  out$WithinNoShift <- ifelse(is.finite(out$EffectSize) & is.finite(out$NoShiftLow) & is.finite(out$NoShiftHigh),
    out$EffectSize >= out$NoShiftLow & out$EffectSize <= out$NoShiftHigh, NA)
  out$WithinNoShift[out$Test == "Cluster prevalence"] <- NA
  out$Reference <- c(rep("Matched quantile reference", 3L), "Aggregate node counts", "Aggregate cluster counts")
  out$Note <- paste("Quantile approximation and aggregate marginal resampling;",
    "ranges exclude model-training uncertainty. Monte Carlo draws need not match row-based resampling.")
  if (!cached$parameters$som) {
    index <- out$Test == "Node occupancy"
    out[index, c("EffectSize", "NoShiftLow", "NoShiftHigh", "NoShiftMedian", "Statistic", "P")] <- NA_real_
    out$WithinNoShift[index] <- NA
    out$Note[index] <- "Node occupancy does not apply to this pipeline."
  }
  out
}

#' @export
print.ShareableClusterModel <- function(x, ...) {
  cat("Shareable cluster model: ", x$ProjectionParameters$pipeline, "\n", sep = "")
  cat(length(x$vars_used), "training variables;", length(x$MaskedProjectionCache), "prepared masks\n")
  if (!is.null(x$Specification$sharing$sensitivity)) cat(.ClusterSensitivitySentence(x$Specification$sharing$sensitivity), "\n")
  invisible(x)
}

#' @export
print.ParameterClusterProjection <- function(x, ...) {
  cat("Cluster projection\n", x$ProjectionFit$cohort_verdict, "\n", sep = "")
  if (length(x$Specification$projection$masked_variables)) cat("Masked variables: ",
    paste(x$Specification$projection$masked_variables, collapse = ", "), "\n", sep = "")
  if (!is.null(x$ProjectionFit$missingness)) print(x$ProjectionFit$missingness$patterns)
  print(x$ProjectionFit$summary)
  invisible(x)
}

#' @export
summary.ParameterClusterProjection <- function(object, ...) {
  print(object)
  invisible(object$ProjectionFit)
}
