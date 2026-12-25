.DropUnusedClusterLevels <- function(data, variables) {
  for (variable in intersect(variables, names(data))) {
    if (is.factor(data[[variable]])) {
      data[[variable]] <- droplevels(data[[variable]])
    }
  }
  data
}

# Categories the frozen reduction never saw cannot be projected. Set them to NA
# so the row is handled as an incomplete case, which is how the rest of the
# package treats out-of-support projection input, instead of failing outright.
#' Fit a projectable latent class model for categorical measures
#'
#' @description Fit a latent class model to group participants with similar response patterns.
#'
#' @section Data requirements:
#' Use one categorical response per item and one row per participant. Ordered
#'   responses are treated as categories.
#'
#' @section Choosing the number of clusters:
#' Use `method = "exploratory"` to compare cluster counts in `k_range`. Use `method =
#'   "finalize"` with `final_k` to fit the selected solution.
#'
#' @section Evaluating cluster quality:
#' Compare information criteria, class sizes and item response probabilities. Repeat
#'   the fit with multiple starting values. Use `stability_resamples` to assess how
#'   often the groups recur in subsamples.
#'
#' @section Assigning new participants:
#' Pass the fitted model and the new data to [Cluster_Project()]. Use the fitted item
#'   probabilities to calculate each participant’s probability of membership in each
#'   class.
#'
#' @section Limitations:
#' The model assumes responses are independent within a class. Nearly duplicate items
#'   can affect the selected number of classes.
#'
#' @references
#' `poLCA::poLCA()` fits the latent class models.
#'
#' Linzer DA, Lewis JB (2011). poLCA: An R Package for Polytomous Variable
#' Latent Class Analysis. Journal of Statistical Software, 42(10), 1-29.
#' \doi{10.18637/jss.v042.i10}
#'
#' Lazarsfeld PF, Henry NW. *Latent Structure Analysis*. Houghton
#' Mifflin; 1968.
#'
#' @param data Data frame containing categorical variables.
#' @param variables Variables included in the latent class model.
#' @param k_range Candidate class counts.
#' @param final_k Optional class count; when supplied, fit only this solution.
#' @param ClusterVariableName Output class column name.
#' @param nrep Number of random starts per candidate.
#' @param seed Root random seed; stability uses seed + 1. Random seed controlling latent-class random starts.
#' @param method Either `"exploratory"` or `"finalize"`.
#' @param stability_resamples Number of 90% participant subsample refits.
#' @param stability_progress Whether to print subsample progress messages.
#' @param stability_cores Number of workers for stability refits. `NULL` uses
#'   a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of
#'   available RAM. Explicit values warn when their estimated memory exceeds
#'   this budget.
#' @inheritSection cluster-stability-output Stability output
#' @return A fitted latent-class model with BIC, AIC, log likelihood, entropy,
#'   class-size and subsample stability metrics in `ModelInfo$fit_table`. Log
#'   likelihood and entropy are higher-is-better; AIC and BIC are lower-is-better.
#'   Figures sit beside what they describe: `fit_plot` reviews candidates;
#'   `ModelInfo$plots` holds `response_probabilities`, `item_profiles`,
#'   `bic`, `entropy`, `posterior_map`, and `categorical_composition`; `ModelFit$plots` holds posterior-confidence
#'   figures; and `Stability$plots` holds cluster-recovery and complementary
#'   recovery.
#'   `ModelInfo$StandardErrors` records whether poLCA standard errors are
#'   available. If its variance calculation fails with a matrix-size error,
#'   the same seeded fit is retried without standard errors; estimates and
#'   posterior membership remain available, with the failure reason recorded.
#' @inheritSection cluster-native-output Native output scheme
#' @param k Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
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
CreateClusterModel_LatentClass <- function (data, variables = NULL, method = c("exploratory", "finalize"), k_range = 2:10, final_k = NULL,
    ClusterVariableName = "Cluster", nrep = 20L, seed = 23492L, stability_resamples = 0L, stability_progress = FALSE,
    stability_cores = NULL,
    k = NULL, boundary_margin_threshold = .2, boundary_entropy_threshold = .6, crossfit_folds = 5L)
.ClusterRunModel(match.call(expand.dots = FALSE), .CreateClusterModel_LatentClass, environment())

.CreateClusterModel_LatentClass <- function(data, variables = NULL,
    method = c("exploratory", "finalize"), k_range = 2:10,
    final_k = NULL, ClusterVariableName = "Cluster", nrep = 20L, seed = 23492L,
    stability_resamples = 0L, seed_stability = seed + 1L,
    stability_progress = FALSE, stability_cores = NULL
) {

  supplied <- list(k_range = !missing(k_range), final_k = !missing(final_k))
  if (!requireNamespace("poLCA", quietly = TRUE)) stop("Package 'poLCA' is required.")
  stability_resamples <- .ValidateClusterStability(
    stability_resamples, seed_stability, stability_progress, stability_cores)
  if (!is.data.frame(data)) stop("data must be a data frame.")
  if (is.null(variables)) variables <- names(data)[vapply(data, function(x) is.factor(x) || is.character(x) || is.logical(x) || is.ordered(x), logical(1))]
  if (!length(variables) || length(setdiff(variables, names(data)))) stop("variables must be present categorical columns.")
  df_scidr <- .AddClusterRowID(data)
  training <- df_scidr[variables]
  levels_used <- lapply(training, function(x) levels(factor(x)))
  training[] <- Map(function(x, lev) as.integer(factor(x, levels = lev)), training, levels_used)
  complete <- stats::complete.cases(training); if (!any(complete)) stop("No complete rows available for latent class analysis.")
  formula <- stats::as.formula(paste0("cbind(", paste(ScidrQuoteFormulaNames(variables), collapse = ","), ") ~ 1"))
  method <- .ClusterMethod(method)
  .ValidateClusterLifecycle(method, supplied["k_range"], supplied["final_k"])
  ks <- if (method == "finalize") { if (is.null(final_k)) stop("final_k is required for method = 'finalize'."); final_k } else k_range
  IsStandardErrorFailure <- function(condition) {
    grepl("data length differs from size of matrix", conditionMessage(condition), fixed = TRUE) &&
      grepl("VCE.beta", paste(deparse(conditionCall(condition)), collapse = " "), fixed = TRUE)
  }
  fits <- lapply(ks, function(k) {
    # poLCA uses random starting values. Retrying once with a fixed alternate
    # seed makes a projectable workflow robust to an occasional singular start
    # without changing the selected model when the primary fit succeeds.
    attempted <- unlist(lapply(c(seed + k, seed + 1000L + k), function(start_seed) {
      lapply(unique(c(nrep, 1L)), function(starts) {
        FitCandidate <- function(calc_se) {
          set.seed(start_seed)
          poLCA::poLCA(formula, training[complete, , drop = FALSE],
            nclass = k, nrep = starts, verbose = FALSE, calc.se = calc_se)
        }
        tryCatch(withCallingHandlers(FitCandidate(TRUE), warning = function(w) {
          # poLCA drops a 1 x 1 covariance matrix to a scalar. R CMD check
          # turns the resulting standard-error matrix warning into an error.
          if (IsStandardErrorFailure(w)) stop(simpleError(conditionMessage(w), call = conditionCall(w)))
        }), error = function(e) {
          if (!IsStandardErrorFailure(e)) return(e)
          fit <- tryCatch(FitCandidate(FALSE), error = function(e) e)
          if (!inherits(fit, "error")) attr(fit, "StandardErrorFailure") <- conditionMessage(e)
          fit
        })
      })
    }), recursive = FALSE)
    successful <- Filter(function(x) !inherits(x, "error"), attempted)
    if (length(successful)) successful[[1]] else attempted[[length(attempted)]]
  })
  good <- which(!vapply(fits, inherits, logical(1), what = "error"))
  if (!length(good)) stop("No latent-class candidate could be estimated. ",
    paste(unique(vapply(fits, conditionMessage, character(1))), collapse = "; "))
  rows <- dplyr::bind_rows(lapply(good, function(i) {
    posterior <- fits[[i]]$posterior
    class_sizes <- tabulate(fits[[i]]$predclass, nbins = ks[[i]])
    entropy <- 1 - (-sum(pmax(posterior, .Machine$double.eps) *
      log(pmax(posterior, .Machine$double.eps))) /
      (nrow(posterior) * log(ncol(posterior))))
    dplyr::tibble(Classes = ks[[i]], BIC = fits[[i]]$bic,
      AIC = fits[[i]]$aic, LogLik = fits[[i]]$llik, Entropy = entropy,
      MinClassN = min(class_sizes),
      SizeBalance = min(class_sizes) / max(class_sizes))
  })) %>% dplyr::arrange(.data$BIC)
  Stability <- NULL
  if (stability_resamples > 0L) {
    stabilities <- lapply(good, function(i) {
      reference <- rep(NA_integer_, nrow(df_scidr)); reference[complete] <- fits[[i]]$predclass
      .ClusterSubsampleStability(df_scidr, reference, function(boot, model_seed) {
        fitted <- .CreateClusterModel_LatentClass(boot, variables, method = "finalize",
          final_k = ks[[i]], nrep = nrep, seed = model_seed, stability_resamples = 0L)
        dplyr::select(
          fitted$DataWithClusters, dplyr::all_of(c(".row_id", "Cluster")))
      }, stability_resamples, seed_stability + i, list(Classes = ks[[i]]),
      progress = stability_progress, preserve_levels = variables,
      stability_cores = stability_cores, memory_method = "latent_class",
      memory_variables = variables)
    })
    stability_summary <- dplyr::bind_rows(lapply(stabilities, `[[`, "summary"))
    rows <- dplyr::left_join(rows, stability_summary, by = "Classes")
    Stability <- .CombineClusterStabilities(stabilities, stability_resamples, seed_stability)
  }
  review <- .ClusterAHP(rows, higher = c("Entropy", "MinClassN", "SizeBalance", "ReproducibilityScore"), lower = c("BIC", "AIC"), setting = "latent class count")
  rows <- review$fit_table
  recommended_k <- if (any(rows$Recommended)) rows$Classes[rows$Recommended][[1]] else rows$Classes[[1]]
  best_i <- good[[which(vapply(good, function(i) ks[[i]] == recommended_k, logical(1)))[1]]]
  best <- fits[[best_i]]
  prep <- list(data = df_scidr, complete_rows = complete, variables = variables); ind <- dplyr::tibble(MembershipProbability = rep(NA_real_, nrow(df_scidr)), Uncertainty = rep(NA_real_, nrow(df_scidr)))
  ind$MembershipProbability[complete] <- apply(best$posterior, 1, max); ind$Uncertainty[complete] <- 1 - ind$MembershipProbability[complete]
  for (i in seq_len(ncol(best$posterior))) { ind[[paste0("Prob_", i)]] <- NA_real_; ind[[paste0("Prob_", i)]][complete] <- best$posterior[, i] }
  response_df <- dplyr::bind_rows(lapply(names(best$probs), function(variable) {
    probabilities <- as.data.frame(as.table(best$probs[[variable]]))
    names(probabilities) <- c("Class", "Response", "Probability")
    probabilities$Response <- sub(
      "^.*: ", "", as.character(probabilities$Response))
    probabilities$Variable <- .ClusterVariableLabel(df_scidr, variable)
    probabilities
  }))
  response_df$Class <- .ClusterFactor(
    sub("^.*?([0-9]+)$", "\\1", as.character(response_df$Class)), NULL)
  p_response <- ggplot2::ggplot(response_df,
    ggplot2::aes(x = .data$Response, y = .data$Class, fill = .data$Probability)) +
    ggplot2::geom_tile() + ggplot2::facet_wrap(~Variable, scales = "free_x") +
    ggplot2::scale_fill_viridis_c(limits = c(0, 1)) + ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(
      title = "Class-conditional response probabilities",

      x = "Response", y = "Latent class", fill = "Probability")
  p_item_profiles <- ggplot2::ggplot(
    response_df,
    ggplot2::aes(
      x = .data$Response, y = .data$Probability, color = .data$Class,
      group = .data$Class)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::facet_wrap(~Variable, scales = "free_x") +
    ggplot2::scale_y_continuous(limits = c(0, 1), labels = scales::label_percent()) +
    .ClusterColourScale(response_df$Class) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(
      title = "Latent class item profiles",
      x = "Response", y = "Response probability", color = "Latent class")
  p_posterior_map <- if (ncol(best$posterior) >= 2L) {
    posterior_plot <- as.data.frame(best$posterior)
    posterior_plot$Cluster <- best$predclass
    Cluster_PlotMap(
      posterior_plot, names(posterior_plot)[[1]], names(posterior_plot)[[2]],
      "Cluster", title = "Training cluster review map",

      xlab = "Posterior probability: class 1",
      ylab = "Posterior probability: class 2")
  } else NULL
  ModelInfo <- list(
    lca_model = best, fit_table = rows, levels = levels_used,
    StandardErrors = list(Available = is.null(attr(best, "StandardErrorFailure")),
      Reason = attr(best, "StandardErrorFailure")),
    AHP = review$AHP, response_probabilities = response_df,
    final_k = ncol(best$posterior))
  base <- .ClusterOutput(prep, best$predclass, ClusterVariableName, ind,
    ModelInfo, Stability = Stability)
  individual <- base$DataWithClusters
  # Latent class analysis has no distance metric, so classification uncertainty
  # plays the role distance plays elsewhere: it is what the frozen reference
  # thresholds and the projection triage are built on.
  ModelInfo$FitDiagnostics <- .ClusterFitDiagnostics(
    individual, "Uncertainty", "Classification uncertainty")
  ModelInfo$plots <- .DropNullPlots(list(
    response_probabilities = p_response,
    item_profiles = p_item_profiles,
    bic = .ClusterCandidateCurve(rows, "BIC", "Bayesian information criterion"),
    entropy = .ClusterCandidateCurve(rows, "Entropy", "Classification entropy"),
    categorical_composition = Cluster_PlotComposition(
      base$DataWithClusters, variables, base$DataWithClusters[[ClusterVariableName]]),
    categorical_composition_by_cluster = Cluster_PlotComposition(
      base$DataWithClusters, variables, base$DataWithClusters[[ClusterVariableName]],
      facet_by = "cluster"),
    categorical_enrichment = Cluster_PlotComposition(
      base$DataWithClusters, variables, base$DataWithClusters[[ClusterVariableName]],
      style = "enrichment")))
  base$ModelInfo <- ModelInfo
  base$ModelFit <- .ClusterModelFit(
    individual, "MembershipProbability", "Posterior probability for the assigned class")
  if (!is.null(Stability)) Stability$plots <- .ClusterStabilityPlots(Stability)
  out <- c(list(method = method, vars_used = variables, ClusterVariableName = ClusterVariableName, Preprocessing = list(Scaling = "Categorical", levels = levels_used), fit_plot = Cluster_PlotFitReview(rows)), base)
  out$Stability <- Stability
  out$ModelInfo_LatentClass <- out$ModelInfo
  out$Specification <- .ClusterSpecification(
    "LatentClass", variables, list(seed = seed, seed_stability = seed_stability),
    out$Preprocessing, dplyr::select(rows, dplyr::any_of("Classes")),
    list(k = ncol(best$posterior)), complete,
    list(projection = "frozen class prevalence and item-response probabilities"))
  out$Specification$stability <- if (is.null(Stability)) NULL else Stability$settings
  class(out) <- c("Pipeline_LatentClass", class(out)); out
}

#' Project data onto a latent class model
#' @inheritParams Cluster_Project
#' @return A full-length projection containing posterior class probabilities,
#'   uncertainty, and assignments. `ProjectionFit` triages every projected case
#'   against the frozen training uncertainty reference and holds the projected
#'   uncertainty histogram, the `posterior_map`, the fit-class summaries and
#'   method-specific projection diagnostics.
#' @noRd
#' @export
Cluster_Project.Pipeline_LatentClass <- function (object, data, ClusterVariableName = object$ClusterVariableName, seed = 23492L, unusual_alpha = 0.01, outlier_alpha = 0.001, missing_variables = NULL, mask_recovery_threshold = 0.8, vars_cluster = NULL, min_observed = 0.5, ...) {
  .ProjectClusterNoExtraArgs(...)
  .ClusterRunProjection(match.call(expand.dots = FALSE), .ProjectCluster.Pipeline_LatentClass, environment())
}

.ProjectCluster.Pipeline_LatentClass <- function(object, data, ClusterVariableName = object$ClusterVariableName, ...) {

  vars <- object$vars_used; if (length(setdiff(vars, names(data)))) stop("data is missing required clustering variables.")
  data <- .AddClusterRowID(data, "data")
  out_of_support <- dplyr::bind_rows(lapply(vars, function(variable) {
    values <- as.character(data[[variable]])
    bad <- !is.na(values) & !values %in% object$Specification$preprocessing$levels[[variable]]
    if (!any(bad)) return(dplyr::tibble())
    dplyr::tibble(.row_id = data$.row_id[bad], Variable = variable, Value = values[bad],
      Issue = "category absent from training")
  }))
  prep <- list(data = data, complete_rows = stats::complete.cases(data[vars]), variables = vars)
  coded <- prep$data[vars]; coded[] <- Map(function(x, lev) as.integer(factor(x, levels = lev)), coded, object$Specification$preprocessing$levels)
  valid <- prep$complete_rows & stats::complete.cases(coded); fit <- object$ModelInfo$lca_model; posterior <- matrix(NA_real_, nrow(coded), length(fit$P))
  if (any(valid)) for (row_i in which(valid)) {
    likelihood <- fit$P
    for (v in vars) likelihood <- likelihood * fit$probs[[v]][, coded[[v]][row_i]]
    posterior[row_i, ] <- likelihood / sum(likelihood)
  }
  cl <- rep(NA_integer_, nrow(prep$data)); cl[valid] <- max.col(posterior[valid, , drop = FALSE])
  ind <- dplyr::tibble(
    MembershipProbability = rep(NA_real_, nrow(prep$data)),
    Uncertainty = rep(NA_real_, nrow(prep$data)))
  if (any(valid)) ind$MembershipProbability[valid] <- apply(
    posterior[valid, , drop = FALSE], 1, max)
  ind$Uncertainty[valid] <- 1 - ind$MembershipProbability[valid]
  for (i in seq_len(ncol(posterior))) ind[[paste0("Prob_", i)]] <- posterior[, i]
  p_posterior_map <- if (ncol(posterior) >= 2L) {
    posterior_plot <- as.data.frame(posterior)
    posterior_plot$Cluster <- cl
    Cluster_PlotMap(
      posterior_plot, names(posterior_plot)[[1]], names(posterior_plot)[[2]],
      "Cluster", title = "Projected cluster review map",

      xlab = "Posterior probability: class 1",
      ylab = "Posterior probability: class 2")
  } else NULL
  base <- .ClusterOutput(
    prep, cl[prep$complete_rows], ClusterVariableName, ind, object$ModelInfo)
  individual <- base$DataWithClusters
  ProjectionFit <- .ClusterProjectionFit(
    individual, object$ModelInfo$FitDiagnostics$distance_reference,
    "Uncertainty", "Classification uncertainty",
    training_cluster = object$DataWithClusters$Cluster)
  ProjectionFit$out_of_support <- out_of_support
  ProjectionFit$plots$posterior_map <- p_posterior_map
  out <- c(list(vars_used = vars, ClusterVariableName = ClusterVariableName,
    Preprocessing = object$Specification$preprocessing), base)
  out$ModelFit <- .ClusterModelFit(
    individual, "MembershipProbability", "Posterior probability for the assigned class",
    prefix = "Projected")
  out$ProjectionFit <- ProjectionFit
  class(out) <- c("Project_LatentClass", class(out)); out
}

#' Fit MCA followed by Mclust for nominal categorical data
#'
#' @description Use multiple correspondence analysis (MCA) to summarize categorical responses,
#'   then fit a Gaussian mixture to the coordinates.
#'
#' @section Data requirements:
#' Use categorical variables. Each row represents one participant. Use the same
#'   category coding in both cohorts.
#'
#' @section Choosing the number of clusters:
#' Use `method = "exploratory"` to compare cluster counts in `k_range` and covariance
#'   structures in `models`. Use `method = "finalize"` with `final_k` and `final_model`
#'   to fit the selected solution.
#'
#' @section Evaluating cluster quality:
#' Review the retained dimensions, class sizes and posterior probabilities. Use
#'   `stability_resamples` to assess how often the groups recur in subsamples.
#'
#' @section Assigning new participants:
#' Pass the fitted model and the new data to [Cluster_Project()]. Calculate
#'   coordinates with the training MCA and apply the fitted mixture. Check that new
#'   categories occurred in training.
#'
#' @section Limitations:
#' Rare categories can have a large influence on the coordinates.
#'
#' @references
#' `FactoMineR::MCA()` calculates the component scores.
#' `tidyLPA::estimate_profiles()` fits the mixture models with `mclust`.
#'
#' Lê S, Josse J, Husson F (2008). FactoMineR: A Package for Multivariate
#' Analysis. Journal of Statistical Software, 25(1), 1-18.
#' \doi{10.18637/jss.v025.i01}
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
#' Greenacre M. *Correspondence Analysis in Practice*. 3rd ed.
#' Chapman and Hall/CRC; 2017. Scrucca L et al. mclust 5. *J Stat Softw.* 2016;71(4):1-29. \doi{10.18637/jss.v071.i04}
#'
#' @inheritParams CreateClusterModel_MClust
#' @param variance_threshold Proportion of cumulative inertia to retain when `n_components` is NULL.
#' @param mca_variance_threshold Deprecated. Use `variance_threshold` as a proportion instead of a percentage.
#' @inheritSection cluster-stability-output Stability output
#' @details Projection recomputes MCA coordinates from the new item categories
#'   with the frozen MCA model before evaluating the mixture. Identical response
#'   patterns have identical MCA coordinates. Many repeats and few distinct
#'   patterns can yield very concentrated Gaussian components and near-1
#'   membership posteriors; these are conditional model probabilities, not
#'   externally validated certainty. Finalize messages when distinct training
#'   patterns are fewer than 10 times k, without changing fitting or thresholds.
#' @return A fitted MCA plus Mclust model containing the frozen MCA object,
#'   mixture-model fit and subsample stability metrics, and posterior
#'   probabilities. `ModelInfo$plots` leads with the reduction layer's `scree`
#'   and `loadings`, followed by the mixture-model structure figures in MCA
#'   score space and `categorical_composition` restated on the original items.
#'   BIC/ICL/AIC, entropy, and uncertainty use the same interpretation as Mclust.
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
CreateClusterModel_MCA_MClust <- function (data, variables, method = c("exploratory", "finalize"), k_range = 2:10, models = c(1L, 2L,
    3L, 6L), final_k = NULL, final_model = NULL, ClusterVariableName = "Cluster", seed = 23492L, mca_variance_threshold = lifecycle::deprecated(),
    stability_resamples = 0L, stability_progress = FALSE, stability_cores = NULL,
    k = NULL, model = NULL, n_components = NULL, boundary_margin_threshold = .2, boundary_entropy_threshold = .6, crossfit_folds = 5L,
    components = lifecycle::deprecated(), variance_threshold = 0.75)
.ClusterRunModel(match.call(expand.dots = FALSE), .CreateClusterModel_MCA_MClust, environment())

.CreateClusterModel_MCA_MClust <- function(data, variables,
    method = c("exploratory", "finalize"), k_range = 2:10,
    models = c(1L, 2L, 3L, 6L), final_k = NULL,
    final_model = NULL, ClusterVariableName = "Cluster", seed = 23492L,
    mca_variance_threshold = 75, stability_resamples = 0L,
    seed_stability = seed + 1L, stability_progress = FALSE,
    stability_cores = NULL, components = NULL
) {

  supplied <- list(k_range = !missing(k_range), models = !missing(models),
    final_k = !missing(final_k), final_model = !missing(final_model))
  if (!requireNamespace("FactoMineR", quietly = TRUE)) stop("Package 'FactoMineR' is required.")
  stability_resamples <- .ValidateClusterStability(
    stability_resamples, seed_stability, stability_progress, stability_cores)
  method <- .ClusterMethod(method)
  .ValidateClusterLifecycle(method, supplied[c("k_range", "models")],
    supplied[c("final_k", "final_model")])
  models <- .ResolveMclustModels(models)
  if (method == "finalize") final_model <- .ResolveMclustModels(final_model, "final_model")
  # FactoMineR validates projection levels against the categories it actually
  # saw, so a declared-but-unobserved level would make every later projection
  # fail. Freeze the MCA on observed categories only.
  data <- .DropUnusedClusterLevels(data, variables)
  mca <- MCA_CreateObject(
    data = data, variables = variables,
    variance_threshold = mca_variance_threshold / 100, n_components = components, Relabel = FALSE)
  scores <- as.data.frame(mca$Scores$coord)
  score_vars <- names(scores)
  review_model <- if (identical(method, "finalize")) {
    .CreateClusterModel_MClust(
      scores, score_vars, method = "finalize", final_k = final_k,
      final_model = final_model, ZScoreType = "None",
      ClusterVariableName = ClusterVariableName, seed = seed,
      stability_resamples = 0L)
  } else {
    .CreateClusterModel_MClust(
      scores, score_vars, method = "exploratory", k_range = k_range,
      models = models, ZScoreType = "None", ClusterVariableName = ClusterVariableName,
      seed = seed, stability_resamples = 0L)
  }
  fit_table <- review_model$ModelInfo$fit_table
  Stability <- NULL
  if (stability_resamples > 0L) {
    candidate_rows <- dplyr::distinct(
      fit_table, .data$Model, .data$Classes)
    stabilities <- lapply(seq_len(nrow(candidate_rows)), function(i) {
      candidate_k <- candidate_rows$Classes[[i]]
      candidate_model <- candidate_rows$Model[[i]]
      reference_fit <- .CreateClusterModel_MCA_MClust(
        data, variables, method = "finalize", final_k = candidate_k,
        final_model = candidate_model, ClusterVariableName = ClusterVariableName, seed = seed,
        mca_variance_threshold = mca_variance_threshold,
        stability_resamples = 0L)
      reference <- reference_fit$DataWithClusters$Cluster
      .ClusterSubsampleStability(data, reference, function(boot, model_seed) {
        fitted <- .CreateClusterModel_MCA_MClust(
          boot, variables, method = "finalize", final_k = candidate_k,
          final_model = candidate_model, ClusterVariableName = ClusterVariableName,
          seed = model_seed, mca_variance_threshold = mca_variance_threshold,
          stability_resamples = 0L)
        dplyr::select(
          fitted$DataWithClusters, dplyr::all_of(c(".row_id", "Cluster")))
      }, stability_resamples, seed_stability + i,
      list(Model = candidate_model, Classes = candidate_k),
      progress = stability_progress, preserve_levels = variables,
      stability_cores = stability_cores, memory_method = "mca_mclust",
      memory_variables = variables)
    })
    Stability <- .CombineClusterStabilities(
      stabilities, stability_resamples, seed_stability)
    fit_table <- dplyr::left_join(
      fit_table, Stability$summary, by = c("Model", "Classes"))
  }
  review <- .ClusterAHP(
    fit_table,
    higher = c("Entropy", "MinClusterN", "SizeBalance", "ReproducibilityScore"),
    lower = c("BIC", "ICL", "MaxUncertainty"), setting = "MCA plus Gaussian-mixture model")
  selected_k <- review$AHP$ahp_best_row$Classes[[1]]
  selected_model <- review$AHP$ahp_best_row$Model[[1]]
  model <- .CreateClusterModel_MClust(
    scores, score_vars, method = "finalize", final_k = selected_k,
    final_model = selected_model, ZScoreType = "None", ClusterVariableName = ClusterVariableName,
    seed = seed, stability_resamples = 0L)
  model$method <- method
  model$ModelInfo$fit_table <- review$fit_table
  model$ModelInfo$AHP <- review$AHP
  model$Stability <- Stability
  model$plots$fit_plot <- Cluster_PlotFitReview(review$fit_table)
  df_scidr <- .AddClusterRowID(data)
  individual <- model$DataWithClusters
  model$DataWithClusters <- df_scidr
  for (column in setdiff(names(individual), score_vars)) {
    model$DataWithClusters[[column]] <- individual[[column]]
  }
  model$DataWithClusters[[ClusterVariableName]] <- individual$Cluster
  model$ModelFit$individual <- NULL
  # The inner mixture model built its structure figures in MCA score space,
  # which is where this pipeline clusters. Add the reduction layer's own
  # figures and restate composition on the original items, because that is what
  # a reader has to interpret.
  score_plots <- model$ModelInfo$plots[
    !names(model$ModelInfo$plots) %in% "profiles"]
  model$ModelInfo$plots <- .DropNullPlots(c(
    list(scree = mca$p_scree, loadings = mca$Lollipop),
    score_plots,
    list(
      categorical_composition = Cluster_PlotComposition(
        df_scidr, variables, model$DataWithClusters$Cluster),
      categorical_composition_by_cluster = Cluster_PlotComposition(
        df_scidr, variables, model$DataWithClusters$Cluster,
        facet_by = "cluster"),
      categorical_enrichment = Cluster_PlotComposition(
        df_scidr, variables, model$DataWithClusters$Cluster,
        style = "enrichment"))))
  if (!is.null(Stability)) {
    model$Stability$plots <- .ClusterStabilityPlots(Stability)
  }
  model$vars_used <- variables
  model$Specification$preprocessing <- list(
    Scaling = "MCA", MCAObject = mca, MCAVariables = score_vars,
    categorical_levels = lapply(data[variables], function(x) levels(factor(x))))
  model$Preprocessing <- NULL
  model$MCA <- mca
  model$ModelInfo_MCA <- list(MCAObject = mca, MCAVariables = score_vars)
  model$ModelInfo_MClust <- model$ModelInfo
  model$Specification <- .ClusterSpecification(
    "MCA + Mclust", variables, list(seed = seed, seed_stability = seed_stability),
    model$Specification$preprocessing, model$ModelInfo$fit_table, list(),
    stats::complete.cases(data[variables]))
  model$Specification$stability <- if (is.null(Stability)) NULL else Stability$settings
  class(model) <- c("Pipeline_MCA_MClust", class(model))
  model
}

#' Project data onto an MCA + Mclust model
#' @inheritParams Cluster_Project
#' @return A full-length projection through the frozen MCA and Mclust layers,
#'   with posterior membership in `ModelFit` and the projection triage in
#'   `ProjectionFit`. Incomplete categorical rows are retained with `NA`
#'   assignments.
#' @noRd
#' @export
Cluster_Project.Pipeline_MCA_MClust <- function (object, data, ClusterVariableName = object$ClusterVariableName, seed = 23492L, unusual_alpha = 0.01, outlier_alpha = 0.001, missing_variables = NULL, mask_recovery_threshold = 0.8, vars_cluster = NULL, min_observed = 0.5, ...) {
  .ProjectClusterNoExtraArgs(...)
  .ClusterRunProjection(match.call(expand.dots = FALSE), .ProjectCluster.Pipeline_MCA_MClust, environment())
}

.ProjectCluster.Pipeline_MCA_MClust <- function(object, data, ClusterVariableName = object$ClusterVariableName, ...) {

  vars <- object$vars_used
  if (length(setdiff(vars, names(data)))) {
    stop("data is missing required clustering variables.")
  }
  df_scidr <- .AddClusterRowID(data, "data")
  reference_levels <- object$Specification$preprocessing$categorical_levels %||%
    lapply(object$DataWithClusters[vars], function(x) levels(factor(x)))
  for (variable in vars) {
    values <- as.character(df_scidr[[variable]])
    values[!is.na(values) & !values %in% reference_levels[[variable]]] <- NA_character_
    df_scidr[[variable]] <- factor(values, levels = reference_levels[[variable]])
  }
  complete <- stats::complete.cases(df_scidr[vars])
  prep <- list(data = df_scidr, complete_rows = complete, variables = vars)
  if (!any(complete)) {
    individual <- dplyr::tibble(
      MembershipProbability = rep(NA_real_, nrow(df_scidr)),
      Uncertainty = rep(NA_real_, nrow(df_scidr)))
    result <- .ClusterOutput(
      prep, integer(), ClusterVariableName, individual, object$ModelInfo)
    ProjectionFit <- NULL
    ModelFit <- result$ModelFit
  } else {
    # FactoMineR prefixes duplicated category labels across items (e.g. yes/no).
    # Match by the frozen level order, retaining the user's labels in df_scidr.
    df_MCA <- df_scidr[complete, vars, drop = FALSE]
    frozen_items <- object$Specification$preprocessing$MCAObject$mcaresults$call$X
    for (variable in vars) {
      internal_levels <- levels(frozen_items[[variable]])
      values <- internal_levels[match(as.character(df_MCA[[variable]]), reference_levels[[variable]])]
      df_MCA[[variable]] <- factor(values, levels = internal_levels)
    }
    scores <- as.data.frame(FactoMineR::predict.MCA(
      object$Specification$preprocessing$MCAObject$mcaresults,
      newdata = df_MCA)$coord)
    score_variables <- object$Specification$preprocessing$MCAVariables
    # A one-component training score vector was named V1 by as.data.frame().
    # Prediction returns a matrix; restore the saved score names by position.
    scores <- scores[, seq_along(score_variables), drop = FALSE]
    names(scores) <- score_variables
    score_model <- object
    score_model$vars_used <- names(scores)
    score_model$Specification$preprocessing <- list(ZScoreType = "None", Scaling = "None")
    class(score_model) <- "Pipeline_MClust"
    projected_scores <- .ProjectCluster.Pipeline_MClust(
      score_model, scores, ClusterVariableName)
    reduced <- projected_scores$DataWithClusters
    indicator_names <- setdiff(names(reduced), "Cluster")
    individual <- .PadIndividual(
      reduced, indicator_names, nrow(df_scidr), complete)
    result <- .ClusterOutput(
      prep, reduced$Cluster, ClusterVariableName, individual, object$ModelInfo)
    ModelFit <- projected_scores$ModelFit
    ModelFit$individual <- result$DataWithClusters
    ProjectionFit <- projected_scores$ProjectionFit
    ProjectionFit$individual <- result$DataWithClusters
    ProjectionFit$plots$categorical_composition <- Cluster_PlotComposition(
      df_scidr, vars, result$DataWithClusters$Cluster)
  }
  projected <- c(list(
    vars_used = vars, ClusterVariableName = ClusterVariableName,
    Preprocessing = object$Specification$preprocessing), result)
  projected$ModelFit <- ModelFit
  projected$ProjectionFit <- ProjectionFit
  class(projected) <- c("Project_MCAMclust", class(projected))
  projected
}
