# Internal scope for assignment-only benchmark fits and projections.
.NativeCalibrationState <- new.env(parent = emptyenv())
.NativeCalibrationState$enabled <- TRUE

#' Run assignment-only internal work without novelty calibration
#' @param code Internal candidate fitting/projection expression.
#' @return The expression result; the previous calibration scope is restored.
#' @noRd
.WithoutNativeCalibration <- function(code) {
  old <- .NativeCalibrationState$enabled
  on.exit(.NativeCalibrationState$enabled <- old)
  .NativeCalibrationState$enabled <- FALSE
  force(code)
}

#' Resolve a finalized native specification for a fold refit
#' @param model Canonical full fitted model.
#' @param worker Private fitting worker.
#' @param args Resolved original constructor arguments.
#' @return Fold-fitting argument list, without selection or stability work.
#' @noRd
.NativeFoldArguments <- function(model, worker, args) {
  args[c("k_range", "models", "minPts_range", "cluster_selection_epsilon_range", "crossfit_folds")] <- NULL
  args$method <- "finalize"
  args$variables <- model$vars_used
  args$stability_resamples <- 0L
  args$stability_progress <- FALSE
  args$stability_cores <- 1L
  selected <- model$Specification$selected
  targets <- c(k = "final_k", model = "final_model", minPts = "final_minPts", epsilon = "final_cluster_selection_epsilon", components = "components")
  for (name in intersect(names(selected), names(targets))) args[[targets[[name]]]] <- selected[[name]]
  args[intersect(names(args), names(formals(worker)))]
}

#' Fit one held-out reference model, using only a fixed covariance fallback chain
#' @param worker Private native constructor.
#' @param args Finalized fold arguments including training data and seed.
#' @param settings Frozen probability-boundary settings.
#' @param validate Optional scoring validator; a failure tries the next allowed covariance family.
#' @return List with model, actual_model and failures. No calibration is recursive.
#' @noRd
.FitNativeNoveltyFold <- function(worker, args, settings, validate = NULL) {
  requested <- args$final_model
  alternatives <- if (is.null(requested)) list(NULL) else as.list(switch(as.character(requested),
    `6` = c(6L, 3L, 1L), `3` = c(3L, 1L), `2` = c(2L, 1L), `1` = 1L))
  failures <- character()
  for (candidate in alternatives) {
    if (!is.null(requested)) args$final_model <- candidate
    result <- tryCatch(suppressWarnings(suppressMessages({
      fitted <- do.call(worker, args)
      fitted$Specification$projection <- settings
      fitted <- .ClusterCompactModel(fitted, names(args$data))
      if (!is.null(validate)) validate(fitted)
      fitted
    })), error = identity)
    if (!inherits(result, "error")) return(list(model = result, actual_model = candidate, failures = failures))
    failures <- c(failures, conditionMessage(result))
  }
  stop("Native cross-fit refit failed at the finalized k/settings: ", paste(unique(failures), collapse = "; "), call. = FALSE)
}

#' Fit training-only normalization for main and reconstruction scores
#' @param parts Training score components.
#' @return NULL for main-only scoring, or a list with main/error center and SD.
#' @noRd
.NativeScoreMoments <- function(parts) {
  if (is.null(parts$reconstruction)) return(NULL)
  Moments <- function(values) {
    finite <- values[is.finite(values)]
    if (!length(finite)) stop("No finite training score moments.", call. = FALSE)
    spread <- if (length(finite) > 1L) stats::sd(finite) else 0
    c(center = mean(finite), sd = max(spread, sqrt(.Machine$double.eps) * max(1, mean(abs(finite)))))
  }
  list(main = Moments(parts$main), error = Moments(parts$reconstruction))
}

#' Score native people using one frozen model and its training normalization
#' @param model Fitted native model.
#' @param data Person rows in input units.
#' @param moments NULL for main-only scores, or frozen main/error moments.
#' @return Numeric scores, NA for unavailable rows. Higher is more unusual.
#' @noRd
.NativeCrossFitScores <- function(model, data, moments) {
  if (!nrow(data) || ("Cluster" %in% names(data) && !any(!is.na(data$Cluster)))) return(rep(NA_real_, nrow(data)))
  parts <- .NativeNoveltyParts(model, data, missing_categories = TRUE)
  if (is.null(moments)) return(parts$main)
  if (is.null(parts$reconstruction)) stop("Reconstruction score is unavailable for the finalized component specification.", call. = FALSE)
  (parts$main - moments$main[["center"]]) / moments$main[["sd"]] +
    (parts$reconstruction - moments$error[["center"]]) / moments$error[["sd"]]
}

#' Attach a single selected model's balanced cross-fitted reference
#' @param model Canonical fitted model; its assignments and fitted parameters are retained.
#' @param worker,args Private worker and resolved original fitting arguments.
#' @param folds Integer fold count, between two and eligible training size.
#' @param seed Isolated cross-fitting seed.
#' @return Model with row-aligned scores in ModelInfo_* ProjectionReference and
#'   fold settings, seeds, covariance deviations and failure messages in Specification.
#' @noRd
.NativeCrossFit <- function(model, worker, args, folds = 5L, seed = 23492L) {
  people <- model$DataWithClusters
  eligible <- !is.na(people$Cluster)
  n <- sum(eligible)
  if (length(folds) != 1L || !is.numeric(folds) || !is.finite(folds) || folds != floor(folds) || folds < 2 || folds > n)
    stop("crossfit_folds must be an integer between 2 and the eligible training count.", call. = FALSE)
  .WithClusterSeed(seed, {
    fold <- sample(rep(seq_len(folds), length.out = n))
    rows <- which(eligible)
    score <- rep(NA_real_, nrow(people))
    membership <- rep(NA_integer_, nrow(people))
    membership[rows] <- fold
    settings <- model$Specification$projection
    fold_args <- .NativeFoldArguments(model, worker, args)
    full_parts <- .NativeNoveltyParts(model, people, missing_categories = TRUE)
    full_moments <- .NativeScoreMoments(full_parts)
    if (any(!is.finite(.NativeCrossFitScores(model, people, full_moments)[eligible])))
      stop("The full model has unavailable novelty scores; refit with usable cores/categories and fixed components.", call. = FALSE)
    details <- vector("list", folds)
    fold_models <- vector("list", folds)
    for (j in seq_len(folds)) {
      training <- rows[fold != j]
      held <- rows[fold == j]
      current <- fold_args
      current$data <- people[training, unique(c(model$vars_used, model$id_var)), drop = FALSE]
      current_seed <- as.integer((as.double(seed) + j) %% .Machine$integer.max)
      if ("seed" %in% names(formals(worker))) current$seed <- current_seed
      if ("seed_stability" %in% names(formals(worker))) current$seed_stability <- current_seed
      ValidateFold <- function(fitted) {
        if (!identical(as.integer(fitted$Specification$selected$components), as.integer(model$Specification$selected$components)))
          stop("Fold changed the finalized component count.")
        if (!identical(fitted$vars_used, model$vars_used)) stop("Fold changed fitting variables.")
        training_parts <- .NativeNoveltyParts(fitted, fitted$DataWithClusters, missing_categories = TRUE)
        fold_moments <- .NativeScoreMoments(training_parts)
        if (is.null(fold_moments) != is.null(full_moments)) stop("Fold changed reconstruction-score availability.")
        held_scores <- .NativeCrossFitScores(fitted, people[held, , drop = FALSE], fold_moments)
        if (any(!is.finite(held_scores))) stop("Unavailable held-out scores: absent category support or usable cores.")
      }
      fitted <- tryCatch(.FitNativeNoveltyFold(worker, current, settings, ValidateFold), error = function(error)
        stop("Native cross-fit fold ", j, ": ", conditionMessage(error), call. = FALSE))
      if (!identical(as.integer(fitted$model$Specification$selected$components), as.integer(model$Specification$selected$components)))
        stop("Native cross-fit fold ", j, " changed the finalized component count.", call. = FALSE)
      if (!identical(fitted$model$vars_used, model$vars_used)) stop("Native cross-fit fold ", j, " changed fitting variables.", call. = FALSE)
      train_parts <- .NativeNoveltyParts(fitted$model, fitted$model$DataWithClusters, missing_categories = TRUE)
      moments <- .NativeScoreMoments(train_parts)
      if (is.null(moments) != is.null(full_moments)) stop("Native cross-fit fold ", j, " changed reconstruction-score availability.", call. = FALSE)
      score[held] <- .NativeCrossFitScores(fitted$model, people[held, , drop = FALSE], moments)
      fold_models[[j]] <- .ClusterProjectionParameters(fitted$model)
      if (any(!is.finite(score[held]))) stop("Native cross-fit fold ", j,
        " has unavailable held-out scores (possibly absent categories or usable cores); refit with a scorable specification.", call. = FALSE)
      details[[j]] <- tibble::tibble(Fold = as.integer(j), Seed = current_seed,
        RequestedModel = as.integer(model$Specification$selected$model %||% NA_integer_),
        ActualModel = as.integer(fitted$actual_model %||% NA_integer_),
        TrainingN = as.integer(length(training)), HeldOutN = as.integer(length(held)),
        Failures = paste(fitted$failures, collapse = "; "))
    }
    moments <- full_moments
    table <- tibble::tibble(.row_id = people[[".row_id"]] %||% seq_len(nrow(people)), Fold = membership, Score = score)
    if (length(model$id_var) && model$id_var %in% names(people)) table[[model$id_var]] <- people[[model$id_var]]
    slot <- .ClusterNativeInfo(model)
    synthetic <- model[[slot]]$ProjectionReference$synthetic
    model[[slot]]$ProjectionReference <- list(crossfit = table, score_moments = moments,
      fold_models = fold_models,
      fold_arguments = fold_args[setdiff(names(fold_args), c("data", "variables", "seed", "seed_stability"))],
      score_definition = "Existing native novelty score; reduction terms normalized on each refit's training scores.")
    if (!is.null(synthetic)) model[[slot]]$ProjectionReference$synthetic <- synthetic
    model$Specification$crossfit <- list(crossfit_folds = as.integer(folds), fold_settings = dplyr::bind_rows(details),
      finalized = model$Specification$selected)
    model$Specification$seeds$seed_crossfit <- as.integer(seed)
    df_Folds <- model$Specification$crossfit$fold_settings
    deviated <- !is.na(df_Folds$ActualModel) & !is.na(df_Folds$RequestedModel) &
      df_Folds$ActualModel != df_Folds$RequestedModel
    if (any(deviated)) message("Native cross-fitting used simpler same-k covariance models in fold(s) ",
      paste(which(deviated), collapse = ", "), "; recorded in Specification$crossfit$fold_settings.")
    policy <- .SOMDistancePolicy(n, training = TRUE)
    model$Specification$distance_fit <- policy
    p <- .SOMTrainingConformalP(score)
    model$DataWithClusters <- .NativeCalibratedPeople(people, p, policy,
      slot %in% c("ModelInfo_MClust", "ModelInfo_LatentClass"))
    .ClusterAttachSynthetic(model)
  })
}

#' Require a native held-out reference rather than an optimistic fallback
#' @param model Fitted native model.
#' @return Stored ProjectionReference; errors with refit guidance when unavailable.
#' @noRd
.NativeRequireCrossFit <- function(model) {
  reference <- model[[.ClusterNativeInfo(model)]]$ProjectionReference
  if (is.null(reference$crossfit$Score) || !any(is.finite(reference$crossfit$Score)))
    stop("Cross-fitted native novelty scores are required; refit the model with crossfit_folds enabled.", call. = FALSE)
  reference
}

#' Apply the shared person-level labels without altering native assignments
#' @param people Row-aligned person table with boundary diagnostics.
#' @param p Cross-fitted novelty p-values.
#' @param policy Resolved shared distance policy.
#' @param probabilistic Whether membership uses the boundary flag.
#' @return Person table with NoveltyP, Flag_Outlier, DistanceFit, Membership,
#'   FitClass and false native candidate-group flags (NA for unmapped rows).
#' @noRd
.NativeCalibratedPeople <- function(people, p, policy, probabilistic) {
  proxy <- people
  proxy$SOM_Node <- ifelse(is.na(people$Cluster), NA_integer_, 1L)
  proxy$NoveltyP <- p
  proxy$Flag_NewGroupMember <- ifelse(is.na(people$Cluster), NA, FALSE)
  result <- .SOMPersonFit(proxy, policy, probabilistic)
  result$SOM_Node <- NULL
  result
}
