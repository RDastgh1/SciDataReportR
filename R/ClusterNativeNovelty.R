#' Multiply score rows identically in singleton and cohort projections
#' @param x Numeric person-by-variable matrix.
#' @param weights Frozen variable-by-component matrix.
#' @return Person-by-component matrix with deterministic row calculations.
#' @noRd
.NativeNoveltyMultiply <- function(x, weights) {
  result <- matrix(NA_real_, nrow(x), ncol(weights))
  for (i in seq_len(nrow(x))) result[i, ] <- as.numeric(crossprod(weights, x[i, ]))
  result
}

#' Squared orthogonal reconstruction error in a frozen component subspace
#' @param x Scaled person-by-variable matrix.
#' @param weights Variable-by-component basis for the retained subspace.
#' @return Squared error per person, or NULL for an undefined subspace.
#' @noRd
.NativeNoveltyReconstruction <- function(x, weights) {
  if (is.null(weights) || nrow(weights) != ncol(x) || !ncol(weights) || any(!is.finite(weights))) return(NULL)
  decomposition <- qr(weights)
  if (!decomposition$rank) return(NULL)
  basis <- qr.Q(decomposition)[, seq_len(decomposition$rank), drop = FALSE]
  coordinates <- .NativeNoveltyMultiply(x, basis)
  reconstructed <- .NativeNoveltyMultiply(coordinates, t(basis))
  error <- rowSums((x - reconstructed)^2)
  error[error <= 100 * .Machine$double.eps * pmax(1, rowSums(x^2))] <- 0
  error
}

#' Full mixture negative log density with frozen mixing proportions
#' @param x Numeric person-by-feature matrix in the mixture's fitting units.
#' @param fit Fitted mclust model.
#' @return Negative log mixture density per person; no component assignment used.
#' @noRd
.NativeNoveltyMixture <- function(x, fit) {
  vapply(seq_len(nrow(x)), function(i) -as.numeric(mclust::dens(
    data = x[i, , drop = FALSE], modelName = fit$modelName,
    parameters = fit$parameters, logarithm = TRUE))[1L], numeric(1))
}

#' Frozen native score components, evaluated alike on training and new people
#' @param model Fitted non-SOM pipeline, never modified or refitted.
#' @param data Person rows in original input units.
#' @param missing_categories Use the fitted MCA missing-category schema for new calibration only.
#' @return List with main scores, optional reconstruction errors, and note text.
#'   Missing or non-finite inputs have NA scores. Scoring failures are explained
#'   in note and do not change existing projection decisions.
#' @noRd
.NativeNoveltyParts <- function(model, data, missing_categories = FALSE) {
  result <- list(main = rep(NA_real_, nrow(data)), reconstruction = NULL, note = character())
  if (!nrow(data)) return(result)
  tryCatch({
    variables <- model$vars_used
    if (!all(variables %in% names(data))) stop("required score variables are unavailable")
    valid <- if (missing_categories && inherits(model, "Pipeline_MCA_MClust")) rep(TRUE, nrow(data)) else
      stats::complete.cases(data[, variables, drop = FALSE])
    for (variable in variables) if (is.numeric(data[[variable]])) valid <- valid & is.finite(data[[variable]])
    if ("Cluster" %in% names(data)) valid <- valid & !is.na(data$Cluster)
    slot <- .ClusterNativeInfo(model)
    info <- model[[slot]]
    preprocessing <- model$Specification$preprocessing
    if (slot == "ModelInfo_LatentClass") {
      levels <- preprocessing$levels
      coded <- lapply(variables, function(variable) match(as.character(data[[variable]]), levels[[variable]]))
      valid <- valid & Reduce(`&`, lapply(coded, function(x) !is.na(x)))
      fit <- info$lca_model
      for (i in which(valid)) {
        joint <- log(fit$P)
        for (j in seq_along(variables)) joint <- joint + log(fit$probs[[variables[j]]][, coded[[j]][i]])
        largest <- max(joint)
        result$main[i] <- if (is.finite(largest)) -(largest + log(sum(exp(joint - largest)))) else Inf
      }
      return(result)
    }
    mca <- inherits(model, "Pipeline_MCA_MClust")
    pca <- inherits(model, "Pipeline_PCA_MClust") || inherits(model, "Pipeline_PCA_KMeans")
    if (mca) {
      fit <- preprocessing$MCAObject$mcaresults
      frozen <- fit$call$X[, variables, drop = FALSE]
      reference_levels <- preprocessing$categorical_levels
      coded <- lapply(variables, function(variable) match(as.character(data[[variable]]), reference_levels[[variable]]))
      if (missing_categories) for (j in seq_along(variables)) {
        missing <- is.na(data[[variables[j]]])
        internal <- levels(frozen[[variables[j]]])
        extra <- setdiff(seq_along(internal), seq_along(reference_levels[[variables[j]]]))
        if (any(missing) && length(extra) == 1L) coded[[j]][missing] <- extra
      }
      valid <- valid & Reduce(`&`, lapply(coded, function(x) !is.na(x)))
      if (!any(valid)) return(result)
      df_Internal <- data[valid, variables, drop = FALSE]
      for (j in seq_along(variables)) {
        internal <- levels(frozen[[variables[j]]])
        df_Internal[[j]] <- factor(internal[coded[[j]][valid]], levels = internal)
      }
      # Including the frozen rows retains the complete fitted indicator schema,
      # including any missing-category modalities used by native MCA training.
      indicator <- as.matrix(FactoMineR::tab.disjonctif(rbind(frozen, df_Internal)))
      indicator <- indicator[nrow(frozen) + seq_len(nrow(df_Internal)), , drop = FALSE]
      profile <- indicator / rowSums(indicator)
      components <- seq_along(preprocessing$MCAVariables)
      weights <- fit$svd$V[, components, drop = FALSE]
      x <- .NativeNoveltyMultiply(profile, weights)
      result$main[valid] <- .NativeNoveltyMixture(x, info$mclust_model)
      masses <- fit$call$marge.col
      if (length(masses) == ncol(profile) && all(is.finite(masses) & masses > 0)) {
        scaled <- sweep(sweep(profile, 2L, masses, "-"), 2L, sqrt(masses), "/")
        error <- .NativeNoveltyReconstruction(scaled, sweep(weights, 1L, sqrt(masses), "*"))
        if (!is.null(error)) {
          result$reconstruction <- rep(NA_real_, nrow(data))
          result$reconstruction[valid] <- error
        }
      }
      if (is.null(result$reconstruction)) result$note <- "MCA reconstruction unavailable; main score alone."
      return(result)
    }
    if (!any(valid)) return(result)
    if (slot == "ModelInfo_GowerPAM") {
      distances <- .GowerToMedoids(data[valid, , drop = FALSE], info$medoids, variables, info$GowerSpecification)
      result$main[valid] <- apply(distances, 1L, min)
      return(result)
    }
    x <- .ProjectClusterNumeric(model, data[valid, , drop = FALSE])$X
    if (pca) {
      reduction <- preprocessing$PCAObject
      weights <- as.matrix(reduction$pcaresults$weights)[variables, preprocessing$PCVariables, drop = FALSE]
      parameters <- reduction$ScaleParams
      if (isTRUE(parameters$center)) x <- sweep(x, 2L, parameters$means[variables], "-")
      if (isTRUE(parameters$scale)) {
        scale <- parameters$sds[variables]
        scale[is.na(scale) | scale == 0] <- 1
        x <- sweep(x, 2L, scale, "/")
      }
      error <- .NativeNoveltyReconstruction(x, weights)
      if (is.null(error)) stop("PCA reconstruction subspace is unavailable")
      result$reconstruction <- rep(NA_real_, nrow(data))
      result$reconstruction[valid] <- error
      x <- .NativeNoveltyMultiply(x, weights)
    }
    if (slot == "ModelInfo_MClust") {
      result$main[valid] <- .NativeNoveltyMixture(x, info$mclust_model)
    } else if (slot == "ModelInfo_KMeans" || slot == "ModelInfo_HDBSCAN") {
      centers <- if (slot == "ModelInfo_KMeans") info$kmeans_model$centers else
        info$core_points[info$core_clusters > 0L, , drop = FALSE]
      if (nrow(centers)) result$main[valid] <- vapply(seq_len(nrow(x)), function(i)
        min(sqrt(rowSums(sweep(centers, 2L, x[i, ], "-")^2))), numeric(1)) else
        result$note <- "No training cores: nearest-core novelty reference unavailable."
    } else {
      result$main[valid] <- apply(.HierarchicalMedoidDistances(x, info$medoids, info$distance), 1L, min)
    }
    result
  }, error = function(error) {
    list(main = rep(NA_real_, nrow(data)), reconstruction = NULL,
      note = paste0("Novelty scoring unavailable: ", conditionMessage(error), "."))
  })
}

#' Native training references without direct exemplar self-matches
#' @param model Fitted non-SOM model with row-aligned training people.
#' @return Main scores, optional reconstruction errors and explanatory notes.
#'   HDBSCAN excludes the scored person's own core row. Actual medoid rows and
#'   singleton centroid rows are excluded from their finite reference samples;
#'   distinct duplicate profiles remain eligible. No model is refitted.
#' @noRd
.NativeNoveltyReference <- function(model) {
  df_Training <- model$DataWithClusters
  slot <- .ClusterNativeInfo(model)
  if (slot != "ModelInfo_HDBSCAN") result <- .NativeNoveltyParts(model, df_Training) else
    result <- list(main = rep(NA_real_, nrow(df_Training)), reconstruction = NULL, note = character())
  if (!nrow(df_Training)) return(result)
  tryCatch({
    vars_Score <- model$vars_used
    valid <- stats::complete.cases(df_Training[, vars_Score, drop = FALSE]) & !is.na(df_Training$Cluster)
    for (variable in vars_Score) if (is.numeric(df_Training[[variable]])) valid <- valid & is.finite(df_Training[[variable]])
    rows <- which(valid)
    info <- model[[slot]]
    if (slot == "ModelInfo_HDBSCAN") {
      if (length(rows) != nrow(info$core_points) || length(info$core_clusters) != length(rows))
        stop("training core rows are not aligned with the saved people")
      result$main[rows] <- .HDBSCANNearestCoreDistance(info$core_points, info$core_clusters)
      result$note <- if (any(info$core_clusters > 0L))
        "HDBSCAN reference leaves out each person's own core row; distinct duplicates may still have zero distance." else
        "No training cores: nearest-core novelty reference unavailable."
      return(result)
    }
    excluded <- integer()
    if (slot == "ModelInfo_Hierarchical") {
      if (is.null(info$medoid_row_ids) || is.null(df_Training$.row_id))
        stop("actual training medoid row identifiers are unavailable")
      excluded <- match(info$medoid_row_ids, df_Training$.row_id)
      if (anyNA(excluded)) stop("training medoid row identifiers do not match saved people")
    } else if (slot == "ModelInfo_GowerPAM") {
      indices <- info$pam_model$id.med
      if (length(indices) != nrow(info$medoids) || any(!indices %in% seq_along(rows)))
        stop("actual training medoid indices are unavailable")
      excluded <- rows[indices]
    } else if (slot == "ModelInfo_KMeans") {
      counts <- table(df_Training$Cluster[rows])
      singleton <- names(counts)[counts == 1L]
      excluded <- rows[as.character(df_Training$Cluster[rows]) %in% singleton]
    }
    if (length(excluded)) {
      result$main[excluded] <- NA_real_
      if (!is.null(result$reconstruction)) result$reconstruction[excluded] <- NA_real_
      description <- if (slot == "ModelInfo_KMeans") "singleton centroid" else "medoid"
      result$note <- c(result$note, sprintf(
        "Reference excludes %d actual %s rows of %d complete training people; duplicate non-prototype people are retained.",
        length(excluded), description, length(rows)))
    }
    result
  }, error = function(error) {
    list(main = rep(NA_real_, nrow(df_Training)), reconstruction = NULL,
      note = paste0("Novelty reference unavailable: ", conditionMessage(error), "."))
  })
}

#' Combine main and reconstruction scores using training-only moments
#' @param reference Training main scores.
#' @param projected Projected main scores.
#' @param reference_error Training squared reconstruction errors, or NULL.
#' @param projected_error Projected squared reconstruction errors, or NULL.
#' @return List with reference and projected scores. When reconstruction is
#'   available, both terms are centered and divided by their training SD before
#'   addition. Near-zero SDs use a training-relative numerical floor.
#' @noRd
.NativeNoveltyCombine <- function(reference, projected, reference_error = NULL, projected_error = NULL) {
  if (is.null(reference_error) || is.null(projected_error)) return(list(reference = reference, projected = projected))
  Standardize <- function(training, values) {
    finite <- training[is.finite(training)]
    if (!length(finite)) return(list(reference = training * NA_real_, projected = values * NA_real_))
    center <- mean(finite)
    spread <- if (length(finite) > 1L) stats::sd(finite) else 0
    spread <- max(spread, sqrt(.Machine$double.eps) * max(1, mean(abs(finite))))
    list(reference = (training - center) / spread, projected = (values - center) / spread)
  }
  main <- Standardize(reference, projected)
  error <- Standardize(reference_error, projected_error)
  list(reference = main$reference + error$reference, projected = main$projected + error$projected)
}

#' Informational in-sample novelty ranks for native projections
#' @param model Fitted native pipeline with retained training rows.
#' @param people Projected person table.
#' @return List with p (NoveltyP_InSample) and summary (two standard snapshot
#'   rows). No fit, assignment, probability, flag or model setting is changed.
#' @noRd
.NativeNoveltyScreen <- function(model, people) {
  reference <- .NativeNoveltyReference(model)
  projected <- .NativeNoveltyParts(model, people)
  combined <- .NativeNoveltyCombine(reference$main, projected$main,
    reference$reconstruction, projected$reconstruction)
  p <- .SOMConformalP(combined$projected, combined$reference)
  n <- sum(is.finite(combined$reference))
  scorable <- sum(is.finite(combined$projected) & is.finite(p))
  score_note <- switch(.ClusterNativeInfo(model),
    ModelInfo_MClust = "Score: negative log full mixture density, including mixing weights.",
    ModelInfo_LatentClass = "Score: negative log marginal response-pattern likelihood, summed over classes.",
    ModelInfo_KMeans = "Score: distance to the nearest frozen centroid.",
    ModelInfo_HDBSCAN = "Score: nearest frozen core distance; training references exclude the person itself.",
    "Score: distance to the nearest frozen medoid under the projection rule.")
  if (!is.null(reference$reconstruction)) score_note <- paste(score_note,
    "Main and squared reconstruction-error terms are standardized on training moments and added.")
  note <- unique(c("Informational in-sample screen; can be anti-conservative, not a new-group test or an outlier rule.",
    score_note, reference$note, projected$note))
  if (n < 99L) note <- c(note, "Fewer than 99 finite reference scores: NoveltyP (in-sample) \u2264 0.01 cannot occur.")
  if (!scorable) note <- c(note, if (!n) "Unavailable: no finite training reference scores." else "Unavailable: no finite projected scores.")
  if (any(!is.finite(projected$main) & !is.na(projected$main))) note <- c(note, "Non-finite likelihood scores are unavailable, including zero-likelihood patterns.")
  note <- paste(note[nzchar(note)], collapse = " ")
  summary <- tibble::tibble(
    Metric = c("Median NoveltyP (in-sample)", "Profiles with NoveltyP (in-sample) \u2264 0.01"),
    Value = c(if (scorable) sprintf("%.3f", stats::median(p[is.finite(p)])) else "unavailable",
      if (scorable) sprintf("%.1f%%", 100 * sum(p <= .01, na.rm = TRUE) / scorable) else "unavailable"),
    N = c(NA_integer_, if (scorable) as.integer(sum(p <= .01, na.rm = TRUE)) else NA_integer_),
    OutOf = c(as.integer(scorable), as.integer(scorable)), Note = rep(note, 2L))
  list(p = p, summary = summary)
}
