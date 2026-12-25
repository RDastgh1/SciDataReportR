# Complete or quasi-complete separation exists when all signed margins
# can be nonnegative with at least one strictly positive margin.
RegressionLogisticProblem <- function(fit) {
  if (is.null(fit) || !fit$converged || fit$boundary) return("Logistic model failed to converge")
  design <- stats::model.matrix(fit)
  if (fit$df.residual <= 0 || fit$rank < ncol(design)) return("Singular or saturated logistic model")
  margins <- design * (2 * fit$y - 1)
  margins <- sweep(margins, 2, apply(abs(margins), 2, max), "/")
  # Split unrestricted coefficients into positive and negative parts.
  constraints <- cbind(margins, -margins)
  result <- tryCatch(lpSolve::lp(
    "min", rep(1, ncol(constraints)), rbind(constraints, colSums(constraints)),
    rep(">=", nrow(constraints) + 1L), c(rep(0, nrow(constraints)), 1)
  ), error = function(e) NULL)
  if (is.null(result) || !result$status %in% c(0, 2)) return("Separation check failed")
  if (result$status == 0) return("Complete or quasi-complete logistic separation")
  NULL
}

RegressionFitProblem <- function(model) {
  if (model$rank < length(stats::coef(model))) return("Rank-deficient model with aliased terms")
  if (model$df.residual <= 0) return("No residual degrees of freedom")
  if (inherits(model, "glm") && model$family$family == "binomial") return(RegressionLogisticProblem(model))
  y <- stats::model.response(stats::model.frame(model))
  if (!ComparisonValidFit(model) ||
      stats::sigma(model) <= 100 * .Machine$double.eps * stats::sd(y)) {
    return("No usable residual variation in linear model")
  }
  NULL
}

RegressionWarnBinary <- function(x, outcome) {
  if (is.numeric(x) && setequal(stats::na.omit(x), c(0, 1))) {
    warning("Numeric 0/1 outcome '", outcome,
            "' uses linear regression. Use a two-level factor for logistic regression.", call. = FALSE)
  }
}

RegressionCoxFit <- function(expr) {
  fit <- withCallingHandlers(expr, warning = function(w) {
    if (grepl("infinite|converg|iterations|singular", conditionMessage(w), ignore.case = TRUE)) {
      stop(conditionMessage(w), call. = FALSE)
    }
  })
  if (any(!is.finite(stats::coef(fit)))) stop("Non-estimable Cox coefficient")
  fit
}

.CheckModelRoles <- function(outcomes, predictors, covariates, id_var = NULL) {
  overlap <- unique(c(intersect(outcomes, c(predictors, covariates)),
    intersect(predictors, covariates), intersect(id_var, c(outcomes, predictors, covariates))))
  if (length(overlap)) {
    stop("Use distinct columns for the outcome, predictors, covariates and participant ID. Overlap: ",
      paste(overlap, collapse = ", "), call. = FALSE)
  }
}

.ResamplingIDs <- function(data, id_var) {
  if (is.null(id_var)) return(NULL)
  if (!is.character(id_var) || length(id_var) != 1L || is.na(id_var) ||
      sum(names(data) == id_var) != 1L) stop("id_var must name one ID column.")
  ids <- data[[id_var]]
  if (!is.atomic(ids) || !is.null(dim(ids)) || anyNA(ids) ||
      (is.numeric(ids) && any(!is.finite(ids))) || any(!nzchar(trimws(as.character(ids))))) {
    stop("id_var must contain a nonmissing participant ID on every row.")
  }
  ids
}

.ResamplingUnits <- function(ids, n) {
  if (is.null(ids)) return(as.list(seq_len(n)))
  stopifnot(length(ids) == n)
  unname(split(seq_len(n), match(ids, sort(unique(ids)))))
}

.BootstrapRows <- function(units) {
  unlist(units[sample.int(length(units), length(units), replace = TRUE)], use.names = FALSE)
}

.ResamplingFolds <- function(ids, n, k, seed, strata = NULL) {
  units <- .ResamplingUnits(ids, n)
  if (k < 2L || k > length(units)) stop("CVFolds must be between 2 and the number of available resampling units.")
  withr::local_seed(seed)
  if (is.null(ids) && is.null(strata)) return(sample(rep_len(seq_len(k), n)))
  # Shuffle within outcome strata, then cycle continuously to avoid empty folds.
  order_units <- sample.int(length(units))
  if (!is.null(strata)) {
    groups <- vapply(units, function(rows) {
      values <- unique(strata[rows])
      if (length(values) == 1L) paste0("level:", values) else "mixed"
    }, character(1))
    order_units <- order_units[order(groups[order_units])]
  }
  folds <- integer(n)
  folds[unlist(units[order_units], use.names = FALSE)] <-
    rep(rep_len(seq_len(k), length(units)), lengths(units[order_units]))
  folds
}
