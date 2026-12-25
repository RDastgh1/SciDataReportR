.BiomarkerFit <- function(formula, data, binary, resample = FALSE) {
  notes <- character()
  fit <- tryCatch(withCallingHandlers({
    if (binary && length(unique(data$.scidr_y)) < 2L) stop("Both outcome levels are required.")
    if (resample) {
      if (binary) stats::glm(formula, data, family = stats::binomial()) else stats::lm(formula, data)
    } else if (binary) {
      ScidrObserveInference(stats::glm(formula, data = data, family = stats::binomial()))
    } else {
      ScidrObserveInference(stats::lm(formula, data = data))
    }
  }, warning = function(w) {
    notes <<- c(notes, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) e)
  if (inherits(fit, "error")) return(list(Model = NULL, Status = "failed", Note = conditionMessage(fit)))
  problem <- tryCatch(RegressionFitProblem(fit), error = conditionMessage)
  list(Model = fit, Status = if (is.null(problem)) "ok" else "unreliable",
    Note = paste(unique(c(problem, notes)), collapse = " "))
}

.BiomarkerAUC <- function(y, pred) {
  if (length(unique(y)) != 2L) return(NA_real_)
  n1 <- sum(y == 1)
  (sum(rank(pred)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * (length(y) - n1))
}

.BiomarkerMetrics <- function(y, pred, binary) {
  if (binary) return(c(AUC = .BiomarkerAUC(y, pred), Brier = mean((y - pred)^2)))
  sst <- sum((y - mean(y))^2)
  c(R2 = if (sst > 0) 1 - sum((y - pred)^2) / sst else NA_real_,
    RMSE = sqrt(mean((y - pred)^2)), MAE = mean(abs(y - pred)))
}

.BiomarkerCI <- function(y, pred, metric, R, CILevel, seed, binary = FALSE, units = NULL) {
  if (R < 10 || (!is.null(units) && length(units) < 2L)) return(c(NA_real_, NA_real_))
  withr::local_seed(seed)
  if (is.null(units)) units <- .ResamplingUnits(NULL, length(y))
  values <- vapply(seq_len(R), function(i) {
    index <- .BootstrapRows(units)
    if (binary && length(unique(y[index])) < 2L) return(NA_real_)
    metric(y[index], pred[index])
  }, numeric(1))
  values <- values[is.finite(values)]
  if (length(values) < 10) return(c(NA_real_, NA_real_))
  stats::quantile(values, c((1 - CILevel) / 2, 1 - (1 - CILevel) / 2), names = FALSE)
}

.BiomarkerCalibration <- function(y, pred, groups) {
  # Place each tied block at its midrank. Empty bins are omitted.
  ranks <- rank(signif(pred, 14), ties.method = "average")
  distinct <- sort(unique(ranks))
  bins <- if (length(distinct) <= groups) match(ranks, distinct) else
    ceiling((ranks - 0.5) * groups / length(pred))
  tibble::tibble(Observed = y, Predicted = pred, Group = match(bins, sort(unique(bins)))) %>%
    dplyr::group_by(.data$Group) %>%
    dplyr::summarise(MeanPredicted = mean(sort(.data$Predicted)),
      ObservedRate = mean(.data$Observed), N = dplyr::n(), .groups = "drop")
}

.BiomarkerResample <- function(formula, data, binary, train, test) {
  fit <- .BiomarkerFit(formula, data[train, , drop = FALSE], binary, resample = TRUE)
  output <- list(Predicted = rep(NA_real_, length(test)), Fitted = NULL, Note = fit$Note)
  if (fit$Status != "ok") return(output)
  df_Test <- data[test, , drop = FALSE]
  eligible <- rep(TRUE, length(test))
  for (variable in names(fit$Model$xlevels)) {
    column <- gsub("^`|`$", "", variable)
    if (column %in% names(df_Test)) {
      eligible <- eligible & as.character(df_Test[[column]]) %in% fit$Model$xlevels[[variable]]
    }
  }
  if (any(!eligible)) output$Note <- "Unseen factor level in validation data."
  if (!any(eligible)) return(output)
  pred <- tryCatch(stats::predict(fit$Model, df_Test[eligible, , drop = FALSE], type = "response"),
    error = function(e) e)
  if (inherits(pred, "error")) {
    output$Note <- conditionMessage(pred)
    return(output)
  }
  if (any(!is.finite(pred))) output$Note <- "Nonfinite predictions."
  pred[!is.finite(pred)] <- NA_real_
  output$Predicted[eligible] <- pred
  output$Fitted <- stats::fitted(fit$Model)
  output
}

.BiomarkerValidation <- function(df_analysis, formulas, y, binary, Validation, CVFolds,
                                 BootstrapR, seed, apparent, fits, ids = NULL) {
  empty <- list(Table = tibble::tibble(), Predictions = tibble::tibble(), Details = tibble::tibble())
  if (Validation == "none") return(empty)
  cv <- Validation == "cross_validation"
  n <- length(y)
  units <- .ResamplingUnits(ids, n)
  metrics <- if (binary) c("AUC", "Brier") else c("R2", "RMSE", "MAE")
  withr::local_seed(seed)
  iterations <- if (cv) CVFolds else BootstrapR
  invalid <- length(units) < 2L || (cv && (CVFolds < 2L || CVFolds > length(units)))
  if (cv && !invalid) fold <- .ResamplingFolds(ids, n, CVFolds, seed, if (binary) y)
  tables <- predictions <- details <- list()
  for (name in names(formulas)) {
    baseline <- apparent[[name]]
    if (is.null(baseline)) baseline <- stats::setNames(rep(NA_real_, length(metrics)), metrics)
    df_Table <- tibble::tibble(Model = name, Validation = Validation, Metric = metrics,
      Apparent = unname(baseline[metrics]), Validated = NA_real_, Optimism = NA_real_,
      Status = "unavailable", Note = NA_character_, Requested = iterations, Successful = 0L)
    if (invalid || fits[[name]]$Status != "ok") {
      df_Table$Note <- if (invalid) {
        if (cv) "CVFolds must be between 2 and the number of available resampling units." else
          "Bootstrap requires at least two resampling units."
      } else fits[[name]]$Note
      tables[[name]] <- df_Table
      next
    }
    # The same draws are used across competing models, even after a failed fit.
    set.seed(seed)
    oof <- rep(NA_real_, n)
    differences <- matrix(NA_real_, iterations, length(metrics))
    records <- vector("list", iterations)
    for (i in seq_len(iterations)) {
      train <- if (cv) which(fold != i) else .BootstrapRows(units)
      test <- if (cv) which(fold == i) else seq_len(n)
      result <- .BiomarkerResample(formulas[[name]], df_analysis, binary, train, test)
      valid <- is.finite(result$Predicted)
      if (cv) {
        oof[test] <- result$Predicted
      } else if (all(valid)) {
        differences[i, ] <- .BiomarkerMetrics(y[train], result$Fitted, binary) -
          .BiomarkerMetrics(y, result$Predicted, binary)
      }
      records[[i]] <- data.frame(Model = name, Iteration = i, TrainingRows = length(train),
        AssessmentRows = length(test), PredictedRows = sum(valid),
        Status = if (all(valid)) "ok" else if (cv && any(valid)) "partial" else "failed",
        Note = result$Note)
    }
    details[[name]] <- dplyr::bind_rows(records)
    if (cv) {
      valid <- is.finite(oof)
      if (any(valid)) df_Table$Validated <- unname(.BiomarkerMetrics(y[valid], oof[valid], binary))
      df_Table$Successful <- sum(details[[name]]$Status == "ok")
      df_Table$Status <- ifelse(!is.finite(df_Table$Validated), "unavailable",
        if (all(valid)) "ok" else "partial")
      df_Table$Note[df_Table$Status != "ok"] <- paste(sum(valid), "of", n,
        "rows predicted. See ValidationDetails for failed predictions or undefined metrics.")
      predictions[[name]] <- tibble::tibble(Row = df_analysis$.scidr_row, Fold = fold,
        Model = name, Observed = y, OutOfFoldPrediction = oof, Usable = valid)
    } else {
      df_Table$Successful <- colSums(is.finite(differences))
      usable <- df_Table$Successful >= 10L & is.finite(df_Table$Apparent)
      df_Table$Optimism[usable] <- colMeans(differences, na.rm = TRUE)[usable]
      df_Table$Validated <- df_Table$Apparent - df_Table$Optimism
      df_Table$Status[usable] <- ifelse(df_Table$Successful[usable] == iterations, "ok", "partial")
      df_Table$Note <- paste(df_Table$Successful, "of", iterations,
        "usable bootstrap estimates. At least 10 are required for optimism correction.")
    }
    tables[[name]] <- df_Table
  }
  list(Table = dplyr::bind_rows(tables), Predictions = dplyr::bind_rows(predictions),
    Details = dplyr::bind_rows(details))
}
