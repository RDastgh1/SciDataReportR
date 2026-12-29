#' Compare feature-set results across outcomes and adjustment models
#'
#' Fit numeric score predictors against continuous or binary outcomes, or run
#' enrichment from previously fitted feature models, one outcome per table.
#' Keep distinct scales in separate panels. Ranking and selection must use
#' explicitly chosen statistics from a single outcome and contrast.
#' @param data Combined score and outcome data, or named list of feature results for enrichment.
#' @param outcome_vars,predictor_vars Outcomes and numeric scores for regression.
#' @param models Named covariate lists for primary and sensitivity fits.
#' @param analysis Regression on scores, ranked enrichment or overrepresentation.
#' @param collections Feature sets for enrichment.
#' @param score_var,selection_var,threshold Ranking statistic or selection probability and cutoff.
#' @param codebook Optional Variable and Label data.
#' @param ... Additional settings passed to the selected shared analysis.
#' @return Results, Models, Matrices and Plots. Adjustment is internal to each model.
#'
#' @references
#' The ranked enrichment analysis uses `fgsea`.
#'
#' Korotkevich G, Sukhov V, Sergushichev A (2019). Fast gene set enrichment
#' analysis. bioRxiv. \doi{10.1101/060012}
#'
#' @export
#' @seealso [FeatureSet_CreateScoreObject()],
#'   [FeatureSet_ProjectScores()]
#' @examples
#' set.seed(1)
#' df_Study <- data.frame(Group = rep(0:1, 60))
#' df_Study$IL6 <- df_Study$Group + rnorm(120)
#' df_Study$CRP <- 0.5 * df_Study$Group + rnorm(120)
#' df_Study$Fatigue <- df_Study$IL6 + df_Study$CRP + rnorm(120)
#' sets <- list(Inflammation = c("IL6", "CRP"))
#' fit <- FeatureSet_CreateScoreObject(df_Study, sets, methods = "mean_z")
#' analysis <- FeatureSet_AnalyzeOutcomes(fit$CombinedData, outcome_vars = "Fatigue",
#'   predictor_vars = fit$ScoreNames, models = list(Unadjusted = NULL, Adjusted = "Group"))
#' analysis$Results
FeatureSet_AnalyzeOutcomes <- function(
  data, outcome_vars = NULL, predictor_vars = NULL, models = list(Unadjusted = NULL),
  analysis = c("scores", "GSEA", "ORA"), collections = NULL, score_var = "Estimate", selection_var = "FDR",
  threshold = .05, codebook = NULL, ...
) {
  analysis <- match.arg(analysis)
  scores <- analysis == "scores"
  inputs <- if (scores) models else data
  if (!length(inputs) || is.null(names(inputs)) || anyDuplicated(names(inputs)) || any(!nzchar(names(inputs)))) stop("Name each model or outcome uniquely.")
  if (scores && (!length(outcome_vars) || !length(predictor_vars) || !all(vapply(data[predictor_vars], is.numeric, logical(1))))) stop("Supply outcomes and numeric predictors.")
  fits <- lapply(inputs, function(x) {
    if (scores) {
      return(MakeUnivariateRegressionTable(data, outcome_vars, predictor_vars, covariates = x, codebook = codebook, ...))
    }
    df <- EvidenceResults(x)
    if (analysis == "GSEA") {
      return(FeatureSet_AnalyzeGSEA(collections, df, score_var = score_var, codebook = codebook, ...))
    }
    if (!is.numeric(df[[selection_var]])) stop("Supply selection probabilities.")
    df <- df[is.finite(df[[selection_var]]), ]
    FeatureSet_AnalyzeORA(collections, df$Variable[df[[selection_var]] < threshold], df$Variable, codebook = codebook, ...)
  })
  df_all <- dplyr::bind_rows(lapply(fits, "[[", "Results"), .id = if (scores) "Model" else "Outcome")
  if (!nrow(df_all)) {
    return(list(Results = df_all, Models = fits, Matrices = list(), Plots = list()))
  }
  if (scores) {
    df_all$Panel <- paste(df_all$Model, df_all$OutcomeFamily, df_all$EffectType, df_all$Standardization, df_all$Group, sep = " / ")
    df_all$Key <- df_all$Predictor
    df_all$Term <- df_all$PredictorLabel
    df_all$Value <- df_all$Estimate
    df_all$FDR <- df_all$PValueFDR
  } else {
    df_all$Panel <- df_all$Source
    df_all$Value <- if (analysis == "GSEA") df_all$NES else df_all$FoldEnrichment
    df_all$OutcomeLabel <- vapply(df_all$Outcome, FeatureDisplayLabel, character(1), data = list(), codebook = codebook)
  }
  panels <- split(df_all, df_all$Panel)
  matrices <- lapply(panels, function(df) {
    if (anyDuplicated(df[c("Key", "Outcome")])) stop("Multiple results per key and outcome.")
    mat <- matrix(NA_real_, length(unique(df$Key)), length(unique(df$Outcome)), dimnames = list(unique(df$Key), unique(df$Outcome)))
    mat[cbind(df$Key, df$Outcome)] <- df$Value
    mat
  })
  plots <- lapply(panels, function(df) {
    ggplot2::ggplot(df, ggplot2::aes(.data$OutcomeLabel, .data$Term, fill = .data$Value,
      text = FormatPlotTooltip(Outcome = .data$OutcomeLabel, Term = .data$Term, Value = .data$Value))) +
      ggplot2::geom_tile() +
      ggplot2::scale_fill_gradient2(midpoint = if (analysis == "ORA" || (scores && all(df$ReferenceValue == 1))) 1 else 0) +
      ggplot2::theme_bw()
  })
  list(Results = df_all, Models = fits, Matrices = matrices, Plots = plots)
}
