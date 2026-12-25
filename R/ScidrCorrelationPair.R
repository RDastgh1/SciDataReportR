# Pair-specific rows and transformations are shared by inference and scatterplots.
ScidrCorrelationPair <- function(df_Pair, method, min_n, eps, yname, xname) {
  names(df_Pair) <- c("x", "y", if (ncol(df_Pair) > 2L) paste0("covariate", seq_len(ncol(df_Pair) - 2L)))
  keep <- stats::complete.cases(df_Pair)
  for (v in df_Pair) if (is.numeric(v)) keep <- keep & is.finite(v)
  df_Pair <- df_Pair[keep, , drop = FALSE]
  n <- nrow(df_Pair)
  result <- list(r = NA_real_, p = NA_real_, n = n, k = 0L, low = NA_real_, high = NA_real_,
                 rows = which(keep), reason = NA_character_)
  Fail <- function(reason, adjustment = FALSE) {
    result$reason <- reason
    if (adjustment) ScidrRecordInferenceFailure(yname, xname, reason, n, stage = "adjustment")
    result
  }
  if (n < max(3, min_n)) return(Fail("Too few complete observations"))
  x <- df_Pair$x
  y <- df_Pair$y
  Varies <- function(v) length(unique(v)) > 1L
  if (!Varies(x) || !Varies(y)) return(Fail("Constant outcome or predictor"))
  if (ncol(df_Pair) > 2L) {
    if (method == "kendall") return(Fail("Adjusted Kendall inference is unavailable", TRUE))
    df_Cov <- df_Pair[-(1:2)]
    if (!all(vapply(df_Cov, Varies, logical(1)))) {
      return(Fail("Covariate adjustment failed because a covariate is constant", TRUE))
    }
    # Standardize before fitting so residual tolerances are dimensionless.
    Standardize <- function(v) {
      if (method == "spearman") v <- rank(v, ties.method = "average")
      as.numeric(scale(v))
    }
    x <- Standardize(x)
    y <- Standardize(y)
    df_Cov[] <- lapply(df_Cov, function(v) {
      if (is.numeric(v)) Standardize(v) else droplevels(as.factor(v))
    })
    design <- tryCatch(stats::model.matrix(~ ., data = df_Cov), error = function(e) NULL)
    if (is.null(design) || any(!is.finite(design))) return(Fail("Invalid covariate design", TRUE))
    fit <- stats::lm.fit(design, cbind(x, y))
    result$k <- fit$rank - 1L
    residual_df <- n - result$k - 2L
    if (residual_df <= 0) return(Fail("Insufficient degrees of freedom for adjustment", TRUE))
    x <- fit$residuals[, 1]
    y <- fit$residuals[, 2]
    if (min(stats::var(x), stats::var(y)) <= eps) return(Fail("Adjusted correlation could not be estimated because residual variation vanished", TRUE))
    result$r <- max(-1, min(1, unname(stats::cor(x, y))))
    statistic <- result$r * sqrt(residual_df / max(0, 1 - result$r^2))
    result$p <- 2 * stats::pt(-abs(statistic), df = residual_df)
    if (method == "pearson" && residual_df > 1L) {
      ci <- tanh(atanh(result$r) + c(-1, 1) * stats::qnorm(.975) / sqrt(residual_df - 1))
      result$low <- ci[1]
      result$high <- ci[2]
    }
  } else {
    test <- tryCatch(suppressWarnings(stats::cor.test(x, y, method = method)), error = function(e) NULL)
    if (is.null(test) || !is.finite(test$p.value)) return(Fail("Correlation test unavailable"))
    result$r <- unname(test$estimate)
    result$p <- test$p.value
    if (length(test$conf.int)) {
      result$low <- test$conf.int[1]
      result$high <- test$conf.int[2]
    }
  }
  result$x <- x
  result$y <- y
  result
}

CorrelationAdjust <- function(p, scope) {
  if (scope != "matrix") {
    return(ApplyFDRCorrection(p, fdr_scope = scope, outcome_margin = 2, symmetric = FALSE))
  }
  # Overlapping rectangular axes can contain only some mirrored pairs.
  vars_all <- union(rownames(p), colnames(p))
  i <- rep(match(rownames(p), vars_all), ncol(p))
  j <- rep(match(colnames(p), vars_all), each = nrow(p))
  key <- pmin(i, j) + length(vars_all) * as.double(pmax(i, j))
  ok <- is.finite(p) & i != j
  first <- which(ok)[!duplicated(key[ok])]
  p[] <- stats::p.adjust(p[first], "BH")[match(key, key[first])]
  p
}

CorrelationStars <- function(p, threshold, IncludeTrendSymbol = FALSE) {
  stars <- .FormatPValueStars(p, IncludeTrendSymbol = IncludeTrendSymbol)
  stars[is.finite(p) & p >= threshold & stars != "+"] <- ""
  stars[is.finite(p) & p < threshold & stars %in% c("", "+")] <- "*"
  stars
}
