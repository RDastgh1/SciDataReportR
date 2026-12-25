ScidrInteractionLabels <- function(data, variables, labels) {
  if (is.null(labels)) labels <- ScidrDisplayLabels(data, variables)
  if (length(labels) != length(variables) || anyNA(labels) || any(!nzchar(labels))) {
    stop("Supply one nonempty axis label per variable.")
  }
  make.unique(unname(as.character(labels)))
}

ScidrInteractionCell <- function(data, xVar, yVar, interVar, covars) {
  n <- NA_integer_
  term <- paste(xVar, interVar, sep = ":")
  tryCatch({
    if (anyDuplicated(c(xVar, yVar, interVar))) stop("Predictor, moderator and outcome must differ.")
    if (!is.numeric(data[[yVar]])) stop("A numeric outcome is required.")
    interaction <- paste(ScidrQuoteFormulaNames(c(xVar, interVar)), collapse = " * ")
    rhs <- paste(c(ScidrQuoteFormulaNames(covars), interaction), collapse = " + ")
    fml <- stats::as.formula(paste(ScidrQuoteFormulaNames(yVar), "~", rhs))
    model <- ScidrObserveInference(stats::lm(fml, data = data))
    n <- stats::nobs(model)
    problem <- RegressionFitProblem(model)
    if (!is.null(problem)) stop(problem)

    # Match model terms to design columns independently of factor coding.
    term_id <- which(attr(stats::terms(model), "order") == 2L)
    columns <- which(attr(stats::model.matrix(model), "assign") == term_id)
    df_Terms <- ScidrInferenceModelRows(list(Object = model, Outcome = yVar,
                                             Predictor = xVar, N = n))
    df_Coefficients <- df_Terms[columns - 1L, , drop = FALSE]
    df_Cell <- df_Coefficients[1, , drop = FALSE]
    if (length(columns) > 1L) {
      # The interaction is the last term, after all main effects and covariates.
      df_Cell$PValue <- stats::anova(model)[term_id, "Pr(>F)"]
      df_Cell$Term <- term
      df_Cell$EffectType <- "Joint interaction"
      df_Cell[c("Estimate", "RawEstimate", "StdError", "ConfLow", "ConfHigh")] <- NA_real_
    }
    if (!is.finite(df_Cell$PValue)) stop("Interaction test unavailable.")
    df_Cell$Status <- "ok"
    df_Cell$Reason <- NA_character_
    list(Result = df_Cell, Coefficients = df_Coefficients)
  }, error = function(e) {
    list(Result = tibble::tibble(Outcome = yVar, Predictor = xVar, Term = term,
      Estimate = NA_real_, PValue = NA_real_, N = n, EffectType = NA_character_,
      Status = "failed", Reason = conditionMessage(e)), Coefficients = NULL)
  })
}

ScidrInteractionCells <- function(data, xVars, yVars, interVar, covars,
                                  xLabels, yLabels, fdr_scope, PVar, Pthresh) {
  if (!length(xVars) || !length(yVars)) stop("No variables remain after excluding covariates.")
  pairs <- tidyr::expand_grid(i = seq_along(xVars), j = seq_along(yVars))
  fits <- lapply(seq_len(nrow(pairs)), function(k) {
    ScidrInteractionCell(data, xVars[pairs$i[k]], yVars[pairs$j[k]], interVar, covars)
  })
  df_Results <- dplyr::bind_rows(lapply(fits, "[[", "Result"))
  df_Results$PValueFDR <- ApplyFDRCorrection(df_Results$PValue, fdr_scope = fdr_scope,
    outcome_ids = df_Results$Outcome, predictor_ids = df_Results$Predictor)
  df_Plot <- tibble::tibble(X = xLabels[pairs$i], Y = yLabels[pairs$j],
    C = df_Results$Estimate, S = sign(df_Results$Estimate), P = df_Results$PValue,
    P_FDR = df_Results$PValueFDR, P_Selected = if (PVar %in% c("PValueFDR", "AdjustedPValue")) P_FDR else P)
  TileLabel <- function(p) {
    stars <- ScidrPValueStars(p, tiers = ScidrStarTiersThree, ns_label = "", Pthresh = Pthresh)
    direction <- ifelse(is.na(df_Plot$S), "Joint", ifelse(df_Plot$S < 0, "-", "+"))
    ifelse(is.na(p), "na", ifelse(p >= Pthresh, "ns ", paste(direction, stars)))
  }
  df_Plot$sig <- TileLabel(df_Plot$P_Selected)
  df_Plot$sig_FDR <- TileLabel(df_Plot$P_FDR)
  AsMatrix <- function(values) {
    matrix(values, nrow = length(xVars), byrow = TRUE, dimnames = list(xLabels, yLabels))
  }
  list(C = AsMatrix(df_Plot$C), P = AsMatrix(df_Plot$P), PlotData = df_Plot,
       Results = df_Results, Coefficients = dplyr::bind_rows(lapply(fits, "[[", "Coefficients")))
}

ScidrCoefficientMatrix <- function(Data, xVars, yVars, interVar, covars,
                                   xVarLabels, yVarLabels, Relabel, fdr_scope, PVar, Pthresh) {
  if (!Relabel) {
    if (is.null(xVarLabels)) xVarLabels <- xVars
    if (is.null(yVarLabels)) yVarLabels <- yVars
  }
  # Supplied names must exist. `Data[[xVar]]` returns NULL for a name that is not
  # a column, which used to fill the matrix with NA rather than report the typo.
  # Order and length are preserved because xVarLabels/yVarLabels pair positionally.
  ScidrValidateVariables(Data, xVars, "predictor_vars", unique_only = FALSE)
  ScidrValidateVariables(Data, yVars, "outcome_vars", unique_only = FALSE)
  ScidrValidateVariables(Data, covars, "covariates")
  ScidrValidateVariable(Data, interVar, "interVar")
  xVarLabels <- ScidrInteractionLabels(Data, xVars, xVarLabels)
  yVarLabels <- ScidrInteractionLabels(Data, yVars, yVarLabels)
  moderator_label <- if (!Relabel) interVar else unname(ScidrDisplayLabels(Data, interVar))


  # Update xVars and yVars to exclude covars
  xVarLabels <- xVarLabels[xVars %in% setdiff(xVars, covars)]
  yVarLabels <- yVarLabels[yVars %in% setdiff(yVars, covars)]
  xVars <- xVars[xVars %in% setdiff(xVars, covars)]
  yVars <- yVars[yVars %in% setdiff(yVars, covars)]

  cells <- ScidrInteractionCells(Data, xVars, yVars, interVar, covars,
                                 xVarLabels, yVarLabels, fdr_scope, PVar, Pthresh)
  m_G <- cells$PlotData

  effect_colors <- c(
    "+ ***" = "#0B1F5E", "+ **" = "#1769D2", "+ *" = "#B8D8E8",
    "ns " = "#FFFFFF", "- *" = "#F2B29A", "- **" = "#C2185B",
    "- ***" = "#841B37", "na" = "grey70")
  if (any(cells$Results$EffectType == "Joint interaction", na.rm = TRUE)) {
    effect_colors <- c(effect_colors, "Joint *" = "#D4C8E6", "Joint **" = "#9776B8",
                       "Joint ***" = "#593579")
  }

  p <-  m_G %>% ggplot(aes(x = X, y = Y, fill = sig)) + geom_tile(colour = "white", linewidth = 0.4) +
    scale_fill_manual(values = effect_colors, drop = FALSE) +
    theme(plot.subtitle = ggplot2::element_text(size = 7, color = "grey40"),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
          axis.title.x = element_blank(),
          axis.title.y = element_blank()) +
    labs(title = moderator_label, subtitle = if (PVar %in% c("PValueFDR", "AdjustedPValue")) ScidrAdjustedSignificanceSubtitle(fdr_scope) else "Significance: raw p-values (no multiple-comparison correction)")

  p_FDR <-  m_G %>% ggplot(aes(x = X, y = Y, fill = sig_FDR)) + geom_tile(colour = "white", linewidth = 0.4) +
    scale_fill_manual(values = effect_colors, drop = FALSE) +
    theme(plot.subtitle = ggplot2::element_text(size = 7, color = "grey40"),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
          axis.title.x = element_blank(),
          axis.title.y = element_blank()) +
    labs(title = moderator_label, subtitle = ScidrAdjustedSignificanceSubtitle(fdr_scope))

  pvaltable_FDR <- m_G %>% data.frame() %>% dplyr::select(X, Y, P_FDR) %>% tidyr::pivot_wider(names_from = X, values_from = P_FDR)

  # Standardized p-value element aliases (old names kept)
  return(list(C = cells$C, pvals = cells$P, p = p, p_FDR = p_FDR, pvals_FDR = pvaltable_FDR,
              p_fdr = p_FDR, pvals_fdr = pvaltable_FDR,
              Results = cells$Results, Coefficients = cells$Coefficients))
}
