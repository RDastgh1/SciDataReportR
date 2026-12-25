#' Analyze individual feature mediators
#'
#' Fits a linear mediator model and a continuous or binary outcome model for
#' each feature, using \ifelse{latex}{\code{mediation::mediate()}}{\code{\link[mediation:mediate]{mediation::mediate()}}} for causal mediation estimates.
#' These effects require appropriate temporal ordering, consistency, overlap,
#' correct models, and no relevant unmeasured confounding, including confounding
#' of the mediator-outcome relation affected by exposure. Selection and testing
#' in the same sample are exploratory. For binary outcomes, effects are average
#' probability differences, not odds ratios.
#'
#' @param data Data frame with one row per participant.
#'   Ordered exposures, mediators and continuous outcomes use level ranks (1, 2, 3, ...).
#' @param id_var Optional participant ID column. When supplied, IDs must be
#'   complete and unique. These mediation models require one row per person.
#' @param exposure_var,outcome_var Exposure and outcome variable names.
#' @param mediator_vars Numeric feature mediator names.
#' @param outcome_type Continuous or binary outcome.
#' @param positive Positive level of a binary outcome.
#' @param control_value,treat_value Numeric exposure values for the contrast.
#' @param covariates Baseline covariate variable names used in both models.
#' @param sims Number of simulation draws or bootstrap replicates.
#' @param bootstrap Use bootstrap rather than quasi-Bayesian intervals.
#' @param adjust_method Method for adjustment of indirect-effect P-values.
#' @param family Adjust over requested mediators or valid tests.
#' @param include_proportion Include the engine's average proportion mediated.
#'   This is an average of treatment-specific indirect-to-total ratios; it may
#'   be unstable when total effects are near zero and may lie outside 0 to 1.
#'   It is not a fraction of an odds ratio for binary outcomes.
#' @param seed Optional reproducible seed; the prior random state is restored.
#' @return `Results`, per-feature `Fits` with included row indices, and `Metadata`.
#'
#' @references
#' Mediation estimates come from `mediation::mediate()`.
#'
#' Tingley D, Yamamoto T, Hirose K, Keele L, Imai K (2014). mediation: R
#' Package for Causal Mediation Analysis. Journal of Statistical Software,
#' 59(5), 1-38. \doi{10.18637/jss.v059.i05}
#'
#' @export
#' @seealso [Mediation_AnalyzeJointFeatures()],
#'   [MakeUnivariateRegressionTable()]
#' @examples
#' \donttest{
#' set.seed(1)
#' df_Study <- data.frame(Group = rep(0:1, 60))
#' df_Study$IL6 <- df_Study$Group + rnorm(120)
#' df_Study$CRP <- 0.5 * df_Study$Group + rnorm(120)
#' df_Study$Fatigue <- df_Study$IL6 + df_Study$CRP + rnorm(120)
#' fit <- Mediation_AnalyzeFeatures(df_Study, "Group", c("IL6", "CRP"), "Fatigue",
#'   control_value = 0, treat_value = 1, seed = 12)
#' fit$Results
#' }
Mediation_AnalyzeFeatures <- function(data, exposure_var, mediator_vars, outcome_var,
    outcome_type = c("continuous", "binary"), positive = NULL, control_value,
    treat_value, covariates = NULL, sims = 1000L, bootstrap = FALSE,
    adjust_method = "BH", family = c("requested", "valid"),
    include_proportion = FALSE, seed = NULL, id_var = NULL) {
  if (!requireNamespace("mediation", quietly = TRUE)) stop("Install the optional mediation package.")
  outcome_type <- match.arg(outcome_type)
  family <- match.arg(family)
  adjust_method <- match.arg(adjust_method, stats::p.adjust.methods)
  vars_All <- c(exposure_var, mediator_vars, outcome_var, covariates)
  if (!is.data.frame(data) || !is.character(vars_All) || anyNA(vars_All) || anyDuplicated(vars_All) || !length(mediator_vars) || length(exposure_var) != 1L || length(outcome_var) != 1L || !all(vars_All %in% names(data))) stop("Supply distinct existing exposure, outcome, mediator, and covariate names.")
  ids <- .ResamplingIDs(data, id_var)
  if (length(intersect(id_var, vars_All))) stop("Use a separate participant ID column.")
  if (anyDuplicated(ids)) stop("Mediation requires one row per participant.")
  data <- .ScoreOrdinals(data, c(exposure_var, mediator_vars, if (outcome_type == "continuous") outcome_var))
  if (!all(vapply(data[c(exposure_var, mediator_vars)], is.numeric, logical(1)))) stop("Exposure and mediators must be numeric.")
  if (outcome_type == "continuous" && !is.numeric(data[[outcome_var]])) stop("Continuous outcome must be numeric.")
  if (outcome_type == "binary") {
    outcome_levels <- unique(as.character(data[[outcome_var]][!is.na(data[[outcome_var]])]))
    if (length(outcome_levels) != 2L || length(positive) != 1L || is.na(positive) || !as.character(positive) %in% outcome_levels) stop("Specify a positive level of a two-level outcome.")
  }
  if (!is.numeric(control_value) || !is.numeric(treat_value) || length(control_value) != 1L || length(treat_value) != 1L || !is.finite(control_value) || !is.finite(treat_value) || control_value == treat_value) stop("Specify distinct finite numeric exposure values.")
  if (!is.numeric(sims) || length(sims) != 1L || !is.finite(sims) || sims < 2 || sims != floor(sims)) stop("sims must be an integer of at least two.")
  if (!is.logical(bootstrap) || length(bootstrap) != 1L || is.na(bootstrap) || !is.logical(include_proportion) || length(include_proportion) != 1L || is.na(include_proportion)) stop("bootstrap and include_proportion must be TRUE or FALSE.")
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed < 0 || seed != floor(seed)) stop("seed must be a nonnegative integer.")
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    prior_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
    on.exit(if (had_seed) assign(".Random.seed", prior_seed, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    set.seed(seed)
  }
  labels <- ScidrDisplayLabels(data, mediator_vars)
  fits <- lapply(mediator_vars, function(mediator) {
    df_Model <- data[c(exposure_var, mediator, outcome_var, covariates)]
    keep <- stats::complete.cases(df_Model)
    for (variable in names(df_Model)[vapply(df_Model, is.numeric, logical(1))]) keep <- keep & is.finite(df_Model[[variable]])
    df_Model <- droplevels(df_Model[keep, , drop = FALSE])
    vars_Covariates <- if (length(covariates)) paste0("Covariate", seq_along(covariates)) else character()
    names(df_Model) <- c("Exposure", "Mediator", "Outcome", vars_Covariates)
    if (outcome_type == "binary") df_Model$Outcome <- as.integer(as.character(df_Model$Outcome) == as.character(positive))
    result <- tryCatch({
      if (outcome_type == "binary" && length(unique(df_Model$Outcome)) != 2L) stop("Both outcome levels are required in the model sample.")
      fit_m <- stats::lm(stats::reformulate(c("Exposure", vars_Covariates), response = "Mediator"), data = df_Model)
      formula_y <- stats::reformulate(c("Exposure", "Mediator", vars_Covariates), response = "Outcome")
      fit_y <- if (outcome_type == "binary") stats::glm(formula_y, data = df_Model, family = stats::binomial()) else stats::lm(formula_y, data = df_Model)
      for (fit in list(fit_m, fit_y)) {
        problem <- RegressionFitProblem(fit)
        if (!is.null(problem)) stop(problem)
      }
      med <- mediation::mediate(fit_m, fit_y, treat = "Exposure", mediator = "Mediator", control.value = control_value, treat.value = treat_value, sims = sims, boot = bootstrap)
      list(Model = med, MediatorFit = fit_m, OutcomeFit = fit_y, Error = NA_character_)
    }, error = function(e) list(Model = NULL, MediatorFit = NULL, OutcomeFit = NULL, Error = conditionMessage(e)))
    result$Rows <- which(keep)
    result$N <- sum(keep)
    result
  })
  names(fits) <- mediator_vars
  df_Results <- dplyr::bind_rows(lapply(mediator_vars, function(mediator) {
    fit <- fits[[mediator]]
    med <- fit$Model
    value <- function(field, index = NULL) if (is.null(med)) NA_real_ else if (is.null(index)) unname(med[[field]]) else unname(med[[field]][index])
    data.frame(Mediator = mediator, MediatorLabel = unname(labels[[mediator]]), N = fit$N,
      IndirectEffect = value("d.avg"), IndirectLow = value("d.avg.ci", 1), IndirectHigh = value("d.avg.ci", 2), PValue = value("d.avg.p"),
      DirectEffect = value("z.avg"), DirectLow = value("z.avg.ci", 1), DirectHigh = value("z.avg.ci", 2),
      TotalEffect = value("tau.coef"), TotalLow = value("tau.ci", 1), TotalHigh = value("tau.ci", 2),
      ProportionMediated = if (include_proportion) value("n.avg") else NA_real_,
      ProportionLow = if (include_proportion) value("n.avg.ci", 1) else NA_real_, ProportionHigh = if (include_proportion) value("n.avg.ci", 2) else NA_real_,
      Status = if (is.null(med)) "failed" else "fitted", Error = fit$Error)
  }))
  valid <- which(is.finite(df_Results$PValue))
  df_Results$PValueAdjusted <- NA_real_
  if (length(valid)) df_Results$PValueAdjusted[valid] <- stats::p.adjust(df_Results$PValue[valid], method = adjust_method, n = if (family == "requested") length(mediator_vars) else length(valid))
  list(Results = df_Results, Fits = fits, Metadata = list(Exposure = exposure_var, Outcome = outcome_var,
    OutcomeType = outcome_type, Positive = positive, ControlValue = control_value, TreatValue = treat_value,
    Covariates = covariates, Sample = "Mediator-specific complete finite cases", EffectScale = if (outcome_type == "binary") "probability difference" else "outcome units",
    Family = family, AdjustMethod = adjust_method, Sims = sims, Bootstrap = bootstrap,
    ProportionDefinition = if (include_proportion) "mediation n.avg: average of treatment-specific indirect-to-total ratios; unstable near zero total effect" else NULL))
}

#' Analyze a joint set of feature mediators
#'
#' Fits an imputation-based natural effect model with \ifelse{latex}{\code{medflex::neImpute()}}{\code{\link[medflex:neImpute]{medflex::neImpute()}}}
#' and \ifelse{latex}{\code{medflex::neModel()}}{\code{\link[medflex:neModel]{medflex::neModel()}}}. The indirect effect is the joint effect through
#' the whole mediator set, not separate feature effects. Causal interpretation
#' requires temporal ordering, adequate overlap, correct models, and absence of
#' relevant unmeasured exposure, mediator, and outcome confounding. The binary
#' outcome model reports effects on the log-odds scale. Joint proportions
#' mediated are not calculated.
#'
#' @inheritParams Mediation_AnalyzeFeatures
#' @param n_boot Number of bootstrap replicates.
#' @return `Model`, `Results`, `Effects`, `Audit`, and `Metadata`; model failures are
#'   recorded in `Error`. All mediators share a complete-case sample.
#'
#' @references
#' `medflex::neImpute()` imputes the counterfactual outcomes used by
#' `medflex::neModel()`.
#'
#' Steen J, Loeys T, Moerkerke B, Vansteelandt S (2017). medflex: An R
#' Package for Flexible Mediation Analysis using Natural Effect Models.
#' Journal of Statistical Software, 76(11), 1-46.
#' \doi{10.18637/jss.v076.i11}
#'
#' @export
#' @seealso [Mediation_AnalyzeFeatures()],
#'   [MakeUnivariateRegressionTable()]
#' @examples
#' \donttest{
#' set.seed(1)
#' df_Study <- data.frame(Group = rep(0:1, 60))
#' df_Study$IL6 <- df_Study$Group + rnorm(120)
#' df_Study$CRP <- 0.5 * df_Study$Group + rnorm(120)
#' df_Study$Fatigue <- df_Study$IL6 + df_Study$CRP + rnorm(120)
#' fit <- Mediation_AnalyzeJointFeatures(df_Study, "Group", c("IL6", "CRP"),
#'   "Fatigue", seed = 12)
#' fit$Results
#' }
Mediation_AnalyzeJointFeatures <- function(data, exposure_var, mediator_vars, outcome_var,
    outcome_type = c("continuous", "binary"), positive = NULL,
    covariates = NULL, n_boot = 1000L, seed = NULL, id_var = NULL) {
  if (!requireNamespace("medflex", quietly = TRUE)) stop("Install the optional medflex package.")
  outcome_type <- match.arg(outcome_type)
  vars_All <- c(exposure_var, mediator_vars, outcome_var, covariates)
  if (!is.data.frame(data) || !is.character(vars_All) || anyNA(vars_All) || anyDuplicated(vars_All) || !length(mediator_vars) || length(exposure_var) != 1L || length(outcome_var) != 1L || !all(vars_All %in% names(data))) stop("Supply distinct existing exposure, outcome, mediator, and covariate names.")
  ids <- .ResamplingIDs(data, id_var)
  if (length(intersect(id_var, vars_All))) stop("Use a separate participant ID column.")
  if (anyDuplicated(ids)) stop("Mediation requires one row per participant.")
  data <- .ScoreOrdinals(data, c(exposure_var, mediator_vars, if (outcome_type == "continuous") outcome_var))
  if (!all(vapply(data[c(exposure_var, mediator_vars)], is.numeric, logical(1)))) stop("Exposure and mediators must be numeric.")
  if (!setequal(unique(stats::na.omit(data[[exposure_var]])), c(0, 1))) stop("Joint mediation requires numeric exposure levels 0 and 1.")
  if (outcome_type == "continuous" && !is.numeric(data[[outcome_var]])) stop("Continuous outcome must be numeric.")
  if (outcome_type == "binary") {
    outcome_levels <- unique(as.character(data[[outcome_var]][!is.na(data[[outcome_var]])]))
    if (length(outcome_levels) != 2L || length(positive) != 1L || is.na(positive) || !as.character(positive) %in% outcome_levels) stop("Specify a positive level of a two-level outcome.")
  }
  if (!is.numeric(n_boot) || length(n_boot) != 1L || !is.finite(n_boot) || n_boot < 2 || n_boot != floor(n_boot)) stop("n_boot must be an integer of at least two.")
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed < 0 || seed != floor(seed)) stop("seed must be a nonnegative integer.")
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    prior_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
    on.exit(if (had_seed) assign(".Random.seed", prior_seed, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    set.seed(seed)
  }
  df_Model <- data[vars_All]
  keep <- stats::complete.cases(df_Model)
  for (variable in names(df_Model)[vapply(df_Model, is.numeric, logical(1))]) keep <- keep & is.finite(df_Model[[variable]])
  df_Model <- droplevels(df_Model[keep, , drop = FALSE])
  vars_Mediators <- paste0("Mediator", seq_along(mediator_vars))
  vars_Covariates <- if (length(covariates)) paste0("Covariate", seq_along(covariates)) else character()
  names(df_Model) <- c("Exposure", vars_Mediators, "Outcome", vars_Covariates)
  if (outcome_type == "binary") df_Model$Outcome <- as.integer(as.character(df_Model$Outcome) == as.character(positive))
  outcome_family <- if (outcome_type == "binary") stats::binomial() else stats::gaussian()
  result <- tryCatch({
    if (!setequal(unique(df_Model$Exposure), c(0, 1))) stop("Both exposure levels are required in complete cases.")
    if (outcome_type == "binary" && length(unique(df_Model$Outcome)) != 2L) stop("Both outcome levels are required in complete cases.")
    imputation_formula <- stats::reformulate(c("Exposure", vars_Mediators, vars_Covariates), response = "Outcome")
    df_Expanded <- do.call(medflex::neImpute, list(object = imputation_formula, family = outcome_family, nMed = length(vars_Mediators), data = df_Model))
    imputation <- attr(df_Expanded, "model")
    if (inherits(imputation, "lm")) {
      problem <- RegressionFitProblem(imputation)
      if (!is.null(problem)) stop(problem)
    }
    effect_formula <- stats::reformulate(c("Exposure0", "Exposure1", vars_Covariates), response = "Outcome")
    environment(effect_formula)$expData <- df_Expanded
    fit <- do.call(medflex::neModel, list(formula = effect_formula, family = outcome_family, expData = df_Expanded, se = "bootstrap", nBoot = n_boot, progress = FALSE))
    df_Results <- as.data.frame(summary(fit)$coefficients)
    df_Results$Term <- rownames(df_Results)
    rownames(df_Results) <- NULL
    df_Results$ConfLow <- df_Results$Estimate - stats::qnorm(0.975) * df_Results[["Std. Error"]]
    df_Results$ConfHigh <- df_Results$Estimate + stats::qnorm(0.975) * df_Results[["Std. Error"]]
    estimates <- stats::coef(fit)[c("Exposure0", "Exposure1")]
    covariance <- stats::vcov(fit)[c("Exposure0", "Exposure1"), c("Exposure0", "Exposure1"), drop = FALSE]
    effect_estimates <- c(unname(estimates), sum(estimates))
    effect_se <- c(sqrt(diag(covariance)), sqrt(sum(covariance)))
    df_Effects <- data.frame(Effect = c("Direct", "JointIndirect", "Total"), Estimate = effect_estimates,
      StdError = unname(effect_se), ConfLow = effect_estimates - stats::qnorm(0.975) * effect_se,
      ConfHigh = effect_estimates + stats::qnorm(0.975) * effect_se,
      PValue = 2 * stats::pnorm(-abs(effect_estimates / effect_se)))
    list(Model = fit, Results = df_Results, Effects = df_Effects, Error = NA_character_)
  }, error = function(e) list(Model = NULL, Results = data.frame(), Effects = data.frame(), Error = conditionMessage(e)))
  result$Audit <- list(Total = nrow(data), Included = sum(keep), Excluded = sum(!keep), Rows = which(keep))
  result$Metadata <- list(Exposure = exposure_var, Mediators = mediator_vars, Outcome = outcome_var,
    OutcomeType = outcome_type, Positive = positive, Covariates = covariates, ControlValue = 0, TreatValue = 1,
    EffectScale = if (outcome_type == "binary") "log odds" else "outcome units", BootstrapSamples = n_boot,
    Sample = "Common complete finite cases", IndirectEffect = "Joint effect through the mediator set",
    ConfidenceInterval = "95% normal approximation using bootstrap standard errors")
  result
}
