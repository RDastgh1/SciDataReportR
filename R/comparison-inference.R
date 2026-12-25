ScidrCategoricalTest <- function(tab, method, continuity_correction = FALSE) {
  method <- match.arg(method, c("auto", "chisq", "fisher"))
  tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]

  if (nrow(tab) < 2 || ncol(tab) < 2) {
    return(list(p = NA_real_, label = "Insufficient data", MinExpected = NA_real_))
  }

  # The expected-count check is not a second inferential test.
  expected <- outer(rowSums(tab), colSums(tab)) / sum(tab)
  use_fisher <- method == "fisher" || (method == "auto" && any(expected < 5))

  if (use_fisher) {
    fish <- tryCatch(
      if (nrow(tab) == 2 && ncol(tab) == 2) {
        ScidrObserveInference(stats::fisher.test(tab))
      } else {
        ScidrObserveInference(stats::fisher.test(tab, simulate.p.value = TRUE, B = 10000))
      },
      error = function(e) NULL
    )

    if (!is.null(fish) && !is.null(fish$p.value)) {
      return(list(
        p = as.numeric(fish$p.value), MinExpected = min(expected),
        label = if (nrow(tab) == 2 && ncol(tab) == 2) "Fisher exact" else "Fisher (sim.)"
      ))
    }

    return(list(p = NA_real_, MinExpected = min(expected), label = "Fisher failed"))
  }

  chi <- tryCatch(
    suppressWarnings(ScidrObserveInference(stats::chisq.test(tab, correct = continuity_correction))),
    error = function(e) NULL
  )
  if (is.null(chi)) return(list(p = NA_real_, MinExpected = min(expected), label = "Chi-squared failed"))
  list(p = as.numeric(chi$p.value), MinExpected = min(expected), label = if (continuity_correction && all(dim(tab) == 2L)) "Pearson chi-squared (Yates)" else "Pearson chi-squared")
}

# Use Pearson's uncorrected statistic for magnitude, independently of the test.
.CramersV <- function(counts) {
  counts <- counts[rowSums(counts) > 0, colSums(counts) > 0, drop = FALSE]
  dimension <- min(dim(counts)) - 1L
  if (dimension < 1L) return(NA_real_)
  n <- sum(counts)
  expected <- outer(rowSums(counts), colSums(counts)) / n
  pearson <- sum((counts - expected)^2 / expected)
  sqrt(pearson / (n * dimension))
}

# For contrast k, HC3 variance is a weighted sum of squared residuals.
# Match its first two moments under a homoskedastic normal working model.
# M = I - QQ' projects onto residuals. Avoid forming the n by n matrix M.
ComparisonDfArgs <- function(fit) {
  design <- stats::model.matrix(fit)
  list(q = qr.Q(fit$qr), leverage = stats::hatvalues(fit),
       weights = design %*% summary(fit)$cov.unscaled[colnames(design), colnames(design), drop = FALSE])
}

ComparisonDf <- function(k, dfargs) {
  h <- dfargs$leverage
  if (any(1 - h <= sqrt(.Machine$double.eps))) return(NA_real_)
  w <- (drop(dfargs$weights %*% k) / (1 - h))^2
  # tr(MW)^2 / tr(MWMW), W = diag(w)
  denominator <- sum(w^2 * (1 - 2*h)) + sum(crossprod(dfargs$q, w * dfargs$q)^2)
  if (!is.finite(denominator) || denominator <= 0) return(NA_real_)
  sum(w * (1 - h))^2 / denominator
}

# Approximate Hotelling F for the joint group test. Match the total variance
# of the standardized HC3 covariance to that of a scaled Wishart matrix.
# The working model and contrast weights are the same as for ComparisonDf.
ComparisonJointHC3 <- function(fit, index) {
  args <- ComparisonDfArgs(fit)
  h <- args$leverage
  if (any(1 - h <= sqrt(.Machine$double.eps))) return(NA_real_)
  a <- args$weights[, index, drop = FALSE] / (1 - h)
  expected <- crossprod(a, (1 - h) * a)
  standardized <- a %*% solve(chol(expected))
  # Sum M[i,j]^2 * (standardized[i,] %*% standardized[j,])^2
  # using small cross-products instead of a participant-by-participant matrix.
  q <- length(index)
  moment <- sum((1 - 2*h) * rowSums(standardized^2)^2)
  for (i in seq_len(q)) {
    for (j in seq_len(i)) {
      w <- standardized[,i] * standardized[,j]
      term <- sum(crossprod(args$q, w * args$q)^2)
      moment <- moment + if (i == j) term else 2 * term
    }
  }
  eta <- q * (q + 1) / (2 * moment)
  df <- eta - q + 1
  if (!is.finite(df) || df <= 0) return(NA_real_)
  beta <- stats::coef(fit)[index]
  covariance <- sandwich::vcovHC(fit, type = "HC3")[index,index,drop = FALSE]
  wald <- drop(crossprod(beta, solve(covariance, beta)))
  stats::pf(wald * df / (eta * q), q, df, lower.tail = FALSE)
}

ComparisonHC3 <- function(fit, group, alternative) {
  design <- stats::model.matrix(fit)
  index <- which(attr(design, "assign") == 1L)
  if (!length(index)) return(NA_real_)
  if (length(index) > 1L) return(ComparisonJointHC3(fit, index))
  code <- design[match(levels(group), group), index]
  k <- numeric(ncol(design))
  k[index] <- diff(code)
  df <- ComparisonDf(k, ComparisonDfArgs(fit))
  if (!is.finite(df)) return(NA_real_)
  variance <- sandwich::vcovHC(fit, type = "HC3")[index,index]
  if (!is.finite(variance) || variance <= 0) return(NA_real_)
  statistic <- sign(k[index]) * stats::coef(fit)[index] / sqrt(variance)
  unname(switch(alternative,
    greater = stats::pt(statistic, df, lower.tail = FALSE),
    less = stats::pt(statistic, df),
    two.sided = 2 * stats::pt(-abs(statistic), df)
  ))
}

# Test all group coefficients jointly under the same Jeffreys penalty.
ComparisonFirth <- function(df_Model, formula, group, alternative) {
  tryCatch({
    outcome <- all.vars(formula)[1]
    df_Model[[outcome]] <- as.integer(df_Model[[outcome]]) - 1L
    design <- stats::model.matrix(formula, df_Model)
    index <- which(attr(design, "assign") == 1L)
    if (!length(index) || qr(design)$rank < ncol(design) || nrow(design) <= ncol(design)) {
      return(NA_real_)
    }
    fit <- logistf::logistf(formula, data = df_Model, pl = FALSE,
                            control = logistf::logistf.control(maxit = 100))
    test <- logistf::logistftest(fit, test = index)
    lr <- 2 * unname(test$loglik[1] - test$loglik[2])
    if (!is.finite(lr) || lr < -1e-7) return(NA_real_)
    lr <- max(lr, 0)
    if (alternative == "two.sided") return(stats::pchisq(lr, length(index), lower.tail = FALSE))
    code <- design[match(levels(group), group), index]
    signed <- sign(diff(code) * fit$coefficients[index]) * sqrt(lr)
    unname(stats::pnorm(signed, lower.tail = alternative == "less"))
  }, warning = function(w) NA_real_, error = function(e) NA_real_)
}

# Screening flags describe the analysis sample. They never select a test.
ComparisonDiagnostics <- function(df_Data, variable, group, covs, continuous) {
  g <- df_Data[[group]]
  y <- df_Data[[variable]]
  complete <- stats::complete.cases(df_Data[, c(group, variable, covs), drop = FALSE])
  total <- as.integer(table(g))
  used <- as.integer(table(g[complete]))
  loss <- 1 - used/total
  flags <- character()
  if (any(used < 10)) flags <- c(flags, "Fewer than 10 complete cases in a group.")
  if (max(loss) >= 0.2 || diff(range(loss)) >= 0.1) {
    flags <- c(flags, "Review missingness and sensitivity to exclusions.")
  }
  overlap <- NA_real_
  if (length(covs) && sum(used > 0) > 1) {
    # R-squared of each group indicator on the adjustment variables.
    overlap <- tryCatch({
      design <- stats::model.matrix(~ ., df_Data[complete, covs, drop = FALSE])
      indicators <- stats::model.matrix(~ 0 + observed, data.frame(observed = droplevels(g[complete])))
      residual <- stats::lm.fit(design, indicators)$residuals
      max(1 - colSums(residual^2)/colSums(scale(indicators, scale = FALSE)^2))
    }, error = function(e) NA_real_)
    if (is.finite(overlap) && overlap >= 0.9) flags <- c(flags, "Group is nearly or fully predicted by covariates.")
  }

  spread <- skew <- extreme <- smallest <- expected <- rep(NA_real_, length(total))
  if (continuous) {
    samples <- split(y[complete], g[complete])
    spread <- vapply(samples, stats::sd, numeric(1))
    skew <- vapply(samples, function(x) {
      if (length(x) < 3 || !isTRUE(stats::sd(x) > 0)) return(NA_real_)
      mean(((x - mean(x))/stats::sd(x))^3)
    }, numeric(1))
    extreme <- vapply(samples, function(x) {
      if (length(x) < 4) return(NA_real_)
      quartiles <- stats::quantile(x, c(0.25, 0.75))
      fence <- 3 * diff(quartiles)
      sum(x < quartiles[1] - fence | x > quartiles[2] + fence)
    }, numeric(1))
    valid <- spread[is.finite(spread)]
    if (length(valid) && min(valid) == 0) flags <- c(flags, "Zero within-group variance.")
    if (length(valid) > 1 && max(valid) > 0 && max(valid) >= 2 * min(valid)) {
      flags <- c(flags, "Group SDs differ at least twofold.")
    }
    if (any(abs(skew) >= 1.5 | extreme > 0, na.rm = TRUE)) {
      flags <- c(flags, "Marked skew or extreme values. Check the outcome scale.")
    }
  } else if (any(complete)) {
    counts <- table(g[complete], factor(y)[complete])
    smallest <- apply(counts, 1, min)
    expected <- used * min(colSums(counts))/sum(used)
    if (any(smallest < 5 | expected < 5)) flags <- c(flags, "Sparse cells. Check inference and model stability.")
  }
  tibble::tibble(Outcome = variable, OutcomeLabel = ScidrDisplayLabels(df_Data, variable, TRUE)[[variable]],
    Group = levels(g), Total = total, Complete = used, Excluded = total - used,
    MissingOutcome = as.integer(table(g[is.na(y)])), ExcludedFraction = loss,
    SD = unname(spread), Skewness = unname(skew), ExtremeCount = unname(extreme),
    MinCell = unname(smallest), MinExpected = expected, MaxGroupR2 = overlap,
    Flags = paste(flags, collapse = " "))
}

.ComparisonAdjustedEffect <- function(fit, group) {
  design <- stats::model.matrix(fit)
  index <- which(attr(design, "assign") == 1L)
  if (nlevels(group) == 2L) {
    # In an additive model the group contrast is the same at every covariate value.
    coding <- design[match(levels(group), group), index]
    return(unname(diff(coding) * stats::coef(fit)[index] / stats::sigma(fit)))
  }
  # Type II sum of squares for group, conditional on all covariates.
  reduced <- stats::lm.fit(design[, -index, drop = FALSE], stats::model.response(stats::model.frame(fit)))
  residual_ss <- stats::deviance(fit)
  sqrt(max(0, sum(reduced$residuals^2) - residual_ss) / residual_ss)
}
