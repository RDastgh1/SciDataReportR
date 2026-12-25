# Each pair is ordered as comparison minus reference. Keep tests on the
# analysis scale so presentation (including referent scaling) cannot change p.
ComparisonPairs <- function(df_Data, variable, group, covs, pairs, parametric,
                            alternative, ancova_method, return_models = FALSE) {
  complete <- stats::complete.cases(df_Data[, c(variable, group, covs), drop = FALSE])
  df_Complete <- df_Data[complete, , drop = FALSE]
  g <- droplevels(df_Complete[[group]])
  df_Complete[[group]] <- g
  y <- df_Complete[[variable]]
  adjusted <- length(covs) > 0L
  comparison <- vapply(pairs, function(pair) pair[1], character(1))
  reference <- vapply(pairs, function(pair) pair[2], character(1))
  Count <- function(level) sum(g == level)
  test <- if (adjusted) {
    switch(ancova_method, HC3 = "HC3 ANCOVA (Satterthwaite)",
           classical = "Classical ANCOVA", HC3_residual = "HC3 ANCOVA (residual df)")
  } else if (parametric) "Welch t-test" else "Wilcoxon rank-sum"
  directional <- alternative != "two.sided"
  if (directional) {
    test <- paste0(test, " (one-sided: ", .ScidrDirectionLabel(df_Data[[group]], alternative), ")")
  }
  n_group <- vapply(comparison, Count, integer(1), USE.NAMES = FALSE)
  n_referent <- vapply(reference, Count, integer(1), USE.NAMES = FALSE)
  df_Pairs <- tibble::tibble(
    Outcome = variable, Predictor = group, TestRole = "Pairwise",
    ComparisonLevel = comparison, ReferenceLevel = reference,
    Term = paste(comparison, reference, sep = " - "), Test = test,
    NGroup = n_group,
    NReferent = n_referent,
    N = if (adjusted) nrow(df_Complete) else n_group + n_referent,
    GroupMean = NA_real_, ReferenceMean = NA_real_, Estimate = NA_real_,
    StandardError = NA_real_, ConfLow = NA_real_, ConfHigh = NA_real_,
    PValue = NA_real_, Status = "failed", Reason = "Missing comparison or reference group"
  )
  valid <- which(df_Pairs$NGroup > 0 & df_Pairs$NReferent > 0)
  fit <- NULL
  Finish <- function() list(Results = df_Pairs, Model = if (return_models) fit else NULL)
  if (!length(valid)) return(Finish())

  # Direction is defined by factor order even if the user displays the
  # opposite contrast. Two-sided intervals always describe the displayed sign.
  side <- alternative
  if (directional && comparison[1] == levels(df_Data[[group]])[1]) {
    side <- if (alternative == "greater") "less" else "greater"
  }
  if (!adjusted) {
    for (i in valid) {
      a <- y[g == comparison[i]]
      b <- y[g == reference[i]]
      result <- tryCatch({
        if (parametric) {
          stats::t.test(a, b, alternative = side)
        } else {
          stats::wilcox.test(a, b, alternative = side, exact = if (directional || anyDuplicated(c(a, b))) FALSE else NULL)
        }
      }, error = function(e) e)
      if (inherits(result, "error") || !is.finite(result$p.value)) {
        df_Pairs$Reason[i] <- if (inherits(result, "error")) conditionMessage(result) else "Undefined test statistic"
        next
      }
      df_Pairs$GroupMean[i] <- mean(a)
      df_Pairs$ReferenceMean[i] <- mean(b)
      df_Pairs$Estimate[i] <- mean(a) - mean(b)
      if (parametric) {
        df_Pairs$StandardError[i] <- result$stderr
        half_width <- stats::qt(0.975, result$parameter) * result$stderr
        df_Pairs$ConfLow[i] <- df_Pairs$Estimate[i] - half_width
        df_Pairs$ConfHigh[i] <- df_Pairs$Estimate[i] + half_width
      }
      df_Pairs$PValue[i] <- result$p.value
    }
  } else {
    estimates <- tryCatch({
      formula <- ScidrRegressionFormula(c(group, covs), outcome = variable)
      fit <- stats::lm(formula, data = df_Complete)
      if (!ComparisonValidFit(fit)) stop("Singular, saturated or degenerate linear model")
      robust <- ancova_method != "classical"
      if (robust && !ComparisonStableHC3(fit)) stop("HC3 unavailable at unit leverage")
      covariance <- if (robust) sandwich::vcovHC(fit, type = "HC3") else stats::vcov(fit)
      if (any(!is.finite(covariance))) stop("Unavailable covariance matrix")
      emm <- emmeans::emmeans(fit, specs = ScidrRegressionFormula(group),
                              data = df_Complete, vcov. = covariance)
      if (ancova_method == "HC3") {
        emm <- stats::update(emm, dffun = ComparisonDf, dfargs = ComparisonDfArgs(fit))
      }
      df_Means <- as.data.frame(emm)
      levels_used <- as.character(df_Means[[group]])
      if (!setequal(levels_used, levels(g))) stop("Group means unavailable")
      contrasts <- lapply(valid, function(i) {
        as.numeric(levels_used == comparison[i]) - as.numeric(levels_used == reference[i])
      })
      names(contrasts) <- paste0("pair", valid)
      ctr <- emmeans::contrast(emm, method = contrasts)
      df_Est <- as.data.frame(summary(ctr, adjust = "none"))
      df_Est <- df_Est[match(names(contrasts), df_Est$contrast), , drop = FALSE]
      df_Est$GroupMean <- df_Means$emmean[match(comparison[valid], levels_used)]
      df_Est$ReferenceMean <- df_Means$emmean[match(reference[valid], levels_used)]
      df_Est
    }, error = function(e) e)
    if (inherits(estimates, "error")) {
      df_Pairs$Reason[valid] <- conditionMessage(estimates)
      return(Finish())
    }
    df_Pairs$Reason[valid] <- "Non-estimable contrast or invalid degrees of freedom"
    ok <- is.finite(estimates$estimate) & is.finite(estimates$SE) & estimates$SE > 0 &
      is.finite(estimates$df) & estimates$df > 0
    idx <- valid[ok]
    if (!length(idx)) return(Finish())
    estimates <- estimates[ok, , drop = FALSE]
    statistic <- estimates$estimate / estimates$SE
    df <- estimates$df
    if (directional && ancova_method == "HC3_residual") df[] <- Inf
    df_Pairs$PValue[idx] <- switch(side,
      greater = stats::pt(statistic, df, lower.tail = FALSE),
      less = stats::pt(statistic, df),
      two.sided = 2 * stats::pt(-abs(statistic), df))
    df_Pairs$GroupMean[idx] <- estimates$GroupMean
    df_Pairs$ReferenceMean[idx] <- estimates$ReferenceMean
    df_Pairs$Estimate[idx] <- estimates$estimate
    df_Pairs$StandardError[idx] <- estimates$SE
    half_width <- stats::qt(0.975, df) * estimates$SE
    df_Pairs$ConfLow[idx] <- estimates$estimate - half_width
    df_Pairs$ConfHigh[idx] <- estimates$estimate + half_width
  }
  success <- is.finite(df_Pairs$PValue)
  df_Pairs$Status[success] <- "ok"
  df_Pairs$Reason[success] <- NA_character_
  Finish()
}

ComparisonValidFit <- function(fit) {
  !is.null(fit) && fit$df.residual > 0 && fit$rank == length(stats::coef(fit)) &&
    is.finite(stats::sigma(fit)) && stats::sigma(fit) > 0
}

ComparisonStableHC3 <- function(fit) {
  all(is.finite(stats::hatvalues(fit)) & 1 - stats::hatvalues(fit) > sqrt(.Machine$double.eps))
}

ComparisonAdjust <- function(p, method) {
  ok <- is.finite(p)
  p[ok] <- stats::p.adjust(p[ok], method = method)
  p
}

ComparisonCheckIDs <- function(data, id_var) {
  if (is.null(id_var)) return(invisible(NULL))
  ScidrValidateVariable(data, id_var, "id_var")
  ids <- data[[id_var]]
  if (anyNA(ids) || any(!nzchar(trimws(as.character(ids)))) || anyDuplicated(ids)) {
    stop("Independent comparisons require one row per participant and nonmissing IDs.")
  }
  invisible(NULL)
}

ComparisonLogData <- function(data, variables, log_vars, relabel, continuous_vars = NULL) {
  if (!length(log_vars)) return(data)
  if (!is.character(log_vars) || !all(log_vars %in% variables)) {
    stop("log_vars must name continuous outcomes.")
  }
  for (var in unique(log_vars)) {
    x <- data[[var]]
    observed <- x[!is.na(x)]
    if (!is.numeric(x) || any(!is.finite(observed) | observed <= 0) ||
        (length(unique(observed)) <= 2 && !var %in% continuous_vars)) {
      stop("log_vars requires positive finite continuous values for ", var)
    }
    label <- ScidrDisplayLabels(data, var, relabel)[[var]]
    data[[var]] <- sjlabelled::set_label(log(as.numeric(x)), paste0("ln(", label, ")"))
  }
  data
}
