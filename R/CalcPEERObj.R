#' Estimate PEER factors
#'
#' Fits the optional PMBio peer R package to centered numeric measurements.
#' Use [PEER_Project()] for approximate scoring of new observations.
#' ProjectionAgreement compares fitted and approximate scores on the training rows.
#' Factor relevance is inverse ARD precision, not percent variance explained.
#' @param data Wide data frame. Input order is retained.
#' @param VarsToReduce Deprecated. Use `variables`.
#' @param variables Distinct numeric measurement column names.
#'   Ordered factors selected here use level ranks (1, 2, 3, ...).
#' @param numFactors Number of hidden factors requested for fitting.
#' @param covariates Optional numeric adjustment columns. Dummy-code factors first.
#' @param Relabel Use variable labels in plots when available.
#' @param scale Standardize measurements using training standard deviations.
#' @param MissingDataStrategy Exclude incomplete rows or stop. Only measurements
#'   and explicit adjustment columns determine eligibility.
#' @return A list with Scores, CombinedData, VarsUsed, Preprocessing, and Mode.
#'   Training adds LoadingTable, FactorTable, ProjectionAgreement, Model,
#'   p_relevance, Lollipop, and p_convergence. No external pointer is required.
#'
#' @references
#' The `peer` package estimates the hidden factors.
#'
#' Stegle O, Piipari M, Parts L (2011). peer: PEER is a collection of
#' Bayesian approaches to infer hidden determinants and their effects from
#' gene expression profiles using factor analysis methods. R package version
#' 1.0.
#'
#' Stegle O, Parts L, Piipari M, Winn J, Durbin R (2012). Using
#' probabilistic estimation of expression residuals (PEER) to obtain
#' increased power and interpretability of gene expression analyses. Nature
#' Protocols, 7, 500-507. \doi{10.1038/nprot.2011.457}
#'
#' \url{https://github.com/PMBio/peer/wiki/Tutorial}
#'
#' @param ReturnCombinedData If TRUE, append scores to the original data in input order.
#'   Excluded rows retain NA scores. Existing columns are preserved. New names
#'   receive suffixes such as `_2` on conflict. See `ScoreNames` for the final names.
#'   FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
#' @export
#' @seealso [PEER_Project()],
#'   [PlotEmbedding()]
#' @examplesIf requireNamespace("peer", quietly = TRUE)
#' \donttest{
#' data(SimulatedPhenotypeData)
#' df_Training <- subset(SimulatedPhenotypeData, Cohort == "Training")
#' vars_Panel <- paste0("Var", 1:6)
#' fit <- PEER_CreateObject(df_Training, variables = vars_Panel, numFactors = 2)
#' head(fit$Scores)
#' fit$LoadingTable
#' }
PEER_CreateObject <- function(data, variables = NULL, numFactors = NULL,
                        covariates = NULL, Relabel = TRUE, scale = TRUE,
                        MissingDataStrategy = c("complete_cases", "stop"), ReturnCombinedData = TRUE,
    VarsToReduce = lifecycle::deprecated()) {
  if (lifecycle::is_present(VarsToReduce)) {
    if (!missing(variables)) stop("Supply only one of variables and VarsToReduce.")
    lifecycle::deprecate_warn("23.0.0", "PEER_CreateObject(VarsToReduce)", "PEER_CreateObject(variables)")
    variables <- VarsToReduce
  }
  MissingDataStrategy <- match.arg(MissingDataStrategy)
  input <- PreparePEERInput(data, variables, covariates, numFactors, MissingDataStrategy)
  x <- input$Measurements
  vars_scores <- .ResolveScoreNames(input$ScoreNames, names(data))
  input$ScoreNames <- vars_scores
  if (!requireNamespace("peer", quietly = TRUE)) stop("Install PMBio peer to fit PEER.")
  if (nrow(x) <= numFactors + length(covariates) + 1L ||
      numFactors + length(covariates) >= length(variables)) stop("Too many factors or covariates.")
  if (!is.logical(scale) || length(scale) != 1L || is.na(scale)) stop("scale must be logical.")
  spread <- apply(x, 2, stats::sd)
  if (any(!is.finite(spread) | spread <= 0)) stop("Remove constant or invalid columns.")
  if (!scale) spread[variables] <- 1
  model <- list(Center = colMeans(x), Scale = spread, Covariates = covariates,
                Version = as.character(utils::packageVersion("peer")))
  x <- base::scale(x, center = model$Center, scale = model$Scale)
  y <- x[, variables, drop = FALSE]
  z <- x[, seq_len(ncol(x)) > length(variables), drop = FALSE]
  if (ncol(z) && qr(z)$rank < ncol(z)) stop("Covariates are linearly dependent.")
  fit <- peer::PEER()
  peer::PEER_setPhenoMean(fit, y)
  peer::PEER_setNk(fit, as.integer(numFactors))
  peer::PEER_setAdd_mean(fit, FALSE)
  if (ncol(z)) peer::PEER_setCovariates(fit, z)
  peer::PEER_update(fit)
  hidden <- ncol(z) + seq_len(numFactors)
  weights <- peer::PEER_getW(fit)
  scores <- peer::PEER_getX(fit)[, hidden, drop = FALSE]
  model$Weights <- weights[, hidden, drop = FALSE]
  dimnames(model$Weights) <- list(variables, vars_scores)
  model$Known <- weights[, seq_len(ncol(z)), drop = FALSE]
  model$Precision <- as.numeric(peer::PEER_getEps(fit))
  relevance <- 1 / peer::PEER_getAlpha(fit)[hidden]
  trace <- as.numeric(peer::PEER_getResidualVars(fit))
  if (any(!is.finite(c(scores, weights, relevance, trace, model$Precision))) ||
      any(model$Precision <= 0)) stop("Invalid PEER estimates.")
  projected <- ComputePEERScores(y, z, model)
  out <- AssemblePEERScores(data, input, scores, variables, "fit", ReturnCombinedData)
  out$Model <- model
  out$ProjectionAgreement <- data.frame(Factor = vars_scores,
    RMSE = sqrt(colMeans((scores - projected)^2)),
    Correlation = vapply(seq_len(numFactors), function(i) {
      if (stats::sd(scores[, i]) == 0 || stats::sd(projected[, i]) == 0) return(NA_real_)
      stats::cor(scores[, i], projected[, i])
    }, numeric(1)))
  out$FactorTable <- data.frame(Factor = vars_scores, Relevance = relevance)
  labels <- vapply(variables, function(v) {
    label <- attr(data[[v]], "label", exact = TRUE)
    if (Relabel && length(label) == 1L && !is.na(label) && nzchar(label)) label else v
  }, character(1))
  out$LoadingTable <- data.frame(Variable = variables, Label = unname(labels), model$Weights)
  df_top <- do.call(rbind, lapply(seq_len(numFactors), function(i) {
    w <- model$Weights[, i]
    idx <- utils::head(order(abs(w), decreasing = TRUE), 10L)
    data.frame(Factor = vars_scores[i], Feature = make.unique(unname(labels))[idx],
               Weight = unname(w[idx]))
  }))
  out$p_relevance <- ggplot2::ggplot(out$FactorTable, ggplot2::aes(.data$Factor, .data$Relevance)) +
    ggplot2::geom_col() + ggplot2::labs(y = "Inverse factor precision") + ggplot2::theme_bw()
  out$Lollipop <- ggplot2::ggplot(df_top, ggplot2::aes(.data$Weight, .data$Feature)) +
    ggplot2::geom_segment(ggplot2::aes(xend = 0, yend = .data$Feature)) +
    ggplot2::geom_point() + ggplot2::facet_wrap(~Factor, scales = "free_y") + ggplot2::theme_bw()
  df_trace <- data.frame(Iteration = seq_along(trace), Residual = trace)
  out$p_convergence <- ggplot2::ggplot(df_trace, ggplot2::aes(.data$Iteration, .data$Residual)) +
    ggplot2::geom_line() + ggplot2::labs(y = "Residual variance") + ggplot2::theme_bw()
  out
}
