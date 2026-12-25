#' Project PEER scores onto new data
#'
#' Uses the fitted feature order, scaling and missing-data policy without refitting.
#' All training features and adjustment columns are required. The peer package
#' is only needed for fitting. Review the training ProjectionAgreement before use.
#' Projection uses a unit normal factor prior and fixed training posterior mean
#' weights and noise precisions. It ignores weight uncertainty and holds known
#' covariates fixed. Scores are approximate and may differ from fitted scores.
#' @param data Data frame of new observations.
#' @param PEERInput Full fitted object from [PEER_CreateObject()].
#' @return A ProjectPEERObj with Scores, CombinedData, LoadingsUsed, PEERObj,
#'   VarsUsed, Center, Scale, Preprocessing and Mode. Excluded rows retain NA scores.
#' @param ReturnCombinedData If TRUE, append scores to the original data in input order.
#'   Projections use the fitted score names. Excluded rows retain NA scores.
#'   If a column already exists, the score gets a suffix such as `_2`. See `ScoreNames`.
#'   FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
#' @export
#' @seealso [PEER_CreateObject()],
#'   [PlotEmbedding()]
#' @examplesIf requireNamespace("peer", quietly = TRUE)
#' \donttest{
#' data(SimulatedPhenotypeData)
#' df_Training <- subset(SimulatedPhenotypeData, Cohort == "Training")
#' vars_Panel <- paste0("Var", 1:6)
#' fit <- PEER_CreateObject(df_Training, variables = vars_Panel, numFactors = 2)
#' df_New <- subset(SimulatedPhenotypeData, Cohort == "Projection")
#' projected <- PEER_Project(df_New, fit)
#' head(projected$Scores)
#' }
PEER_Project <- function(data, PEERInput, ReturnCombinedData = TRUE) {
  if (!is.list(PEERInput) || !identical(PEERInput$Mode, "fit") ||
      !is.list(PEERInput$Model) || !is.matrix(PEERInput$Model$Weights)) {
    stop("Supply a fitted PEER_CreateObject() object as PEERInput.")
  }
  model <- PEERInput$Model
  VarsToReduce <- PEERInput$VarsUsed
  vars_all <- c(VarsToReduce, model$Covariates)
  if (!identical(rownames(model$Weights), VarsToReduce) ||
      !identical(names(model$Center), vars_all) || !identical(names(model$Scale), vars_all) ||
      length(model$Precision) != length(VarsToReduce)) {
    stop("Inconsistent training parameters in PEERInput.")
  }
  input <- PreparePEERInput(data, VarsToReduce, model$Covariates, ncol(model$Weights),
                            PEERInput$Preprocessing$MissingDataStrategy, PEERInput$Preprocessing$OrdinalScores)
  x <- input$Measurements
  x <- base::scale(x, center = model$Center, scale = model$Scale)
  y <- x[, VarsToReduce, drop = FALSE]
  z <- x[, seq_along(vars_all) > length(VarsToReduce), drop = FALSE]
  scores <- ComputePEERScores(y, z, model)
  out <- AssemblePEERScores(data, input, scores, VarsToReduce, "approximate_projection",
    ReturnCombinedData, PEERInput$ScoreNames)
  out$LoadingsUsed <- model$Weights
  if (!ReturnCombinedData) PEERInput$CombinedData <- NULL
  out$PEERObj <- PEERInput
  out$Center <- model$Center
  out$Scale <- model$Scale
  class(out) <- c("ProjectPEERObj", class(out))
  out
}

PreparePEERInput <- function(data, VarsToReduce, covariates, numFactors, MissingDataStrategy, maps = .OrdinalMaps(data, c(VarsToReduce, covariates))) {
  force(maps)
  data <- .ApplyOrdinalMaps(data, maps)
  vars_all <- c(VarsToReduce, covariates)
  if (!is.data.frame(data) || anyDuplicated(names(data)) ||
      !is.character(VarsToReduce) || !length(VarsToReduce) ||
      !(is.null(covariates) || is.character(covariates)) ||
      anyNA(vars_all) || anyDuplicated(vars_all) || !all(vars_all %in% names(data)) ||
      !all(vapply(data[vars_all], function(x) is.numeric(x) && is.null(dim(x)), logical(1)))) {
    stop("Supply distinct numeric measurement and covariate columns.")
  }
  if (!is.numeric(numFactors) || length(numFactors) != 1L || !is.finite(numFactors) ||
      numFactors < 1 || numFactors != floor(numFactors) || numFactors >= length(VarsToReduce)) {
    stop("numFactors must be a positive integer smaller than the feature count.")
  }
  vars_scores <- paste0("PEER", seq_len(numFactors))

  x <- as.matrix(data[vars_all])
  keep <- rowSums(!is.finite(x)) == 0L
  if (!any(keep) || (!all(keep) && MissingDataStrategy == "stop")) {
    stop("Missing or non-finite values prevent scoring.")
  }
  x <- x[keep, , drop = FALSE]
  list(Measurements = x, OrdinalScores = maps, ScoreNames = vars_scores, Keep = keep,
       MissingDataStrategy = MissingDataStrategy)
}

ComputePEERScores <- function(y, z, model) {
  numFactors <- ncol(model$Weights)
  weighted <- model$Weights * model$Precision
  (y - tcrossprod(z, model$Known)) %*% weighted %*%
    solve(crossprod(model$Weights, weighted) + diag(numFactors))
}

AssemblePEERScores <- function(data, input, scores, VarsToReduce, Mode, ReturnCombinedData, preferred = NULL) {
  keep <- input$Keep
  vars_scores <- input$ScoreNames
  aligned <- matrix(NA_real_, nrow(data), length(vars_scores), dimnames = list(NULL, vars_scores))
  aligned[keep, ] <- scores
  c(.ScoreOutput(data, as.data.frame(aligned), ReturnCombinedData, preferred), list(
              VarsUsed = VarsToReduce, Mode = Mode,
              Preprocessing = list(OrdinalScores = input$OrdinalScores, MissingDataStrategy = input$MissingDataStrategy,
                                   IncludedRows = which(keep), ExcludedRows = which(!keep),
                                   N = sum(keep))))
}
