#' Estimate PEER factors
#'
#' Fits the optional PMBio peer R package to centered numeric measurements.
#' Use [ProjectPEER()] for approximate scoring of new observations.
#' ProjectionAgreement compares fitted and approximate scores on the training rows.
#' Factor relevance is inverse ARD precision, not percent variance explained.
#' @param data Wide data frame. Input order is retained.
#' @param VarsToReduce Distinct numeric measurement column names.
#' @param numFactors Number of hidden factors requested for fitting.
#' @param covariates Optional numeric adjustment columns. Dummy-code factors first.
#' @param Relabel Use variable labels in plots when available.
#' @param scale Standardize measurements using training standard deviations.
#' @param MissingDataStrategy Exclude incomplete rows or stop. Only measurements
#'   and explicit adjustment columns determine eligibility.
#' @return A list with Scores, CombinedData, VarsUsed, Preprocessing, and Mode.
#'   Training adds LoadingTable, FactorTable, ProjectionAgreement, Model,
#'   p_relevance, Lollipop, and p_convergence. No external pointer is required.
#' @references \url{https://github.com/PMBio/peer/wiki/Tutorial}
#' @export
CalcPEERObj <- function(data, VarsToReduce = NULL, numFactors = NULL,
                        covariates = NULL, Relabel = TRUE, scale = TRUE,
                        MissingDataStrategy = c("complete_cases", "stop")) {
  MissingDataStrategy <- match.arg(MissingDataStrategy)
  input <- PreparePEERInput(data, VarsToReduce, covariates, numFactors, MissingDataStrategy)
  x <- input$Measurements
  vars_scores <- input$ScoreNames
  if (!requireNamespace("peer", quietly = TRUE)) stop("Install PMBio peer to fit PEER.")
  if (nrow(x) <= numFactors + length(covariates) + 1L ||
      numFactors + length(covariates) >= length(VarsToReduce)) stop("Too many factors or covariates.")
  if (!is.logical(scale) || length(scale) != 1L || is.na(scale)) stop("scale must be logical.")
  spread <- apply(x, 2, stats::sd)
  if (any(!is.finite(spread) | spread <= 0)) stop("Remove constant or invalid columns.")
  if (!scale) spread[VarsToReduce] <- 1
  model <- list(Center = colMeans(x), Scale = spread, Covariates = covariates,
                Version = as.character(utils::packageVersion("peer")))
  x <- base::scale(x, center = model$Center, scale = model$Scale)
  y <- x[, VarsToReduce, drop = FALSE]
  z <- x[, seq_len(ncol(x)) > length(VarsToReduce), drop = FALSE]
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
  dimnames(model$Weights) <- list(VarsToReduce, vars_scores)
  model$Known <- weights[, seq_len(ncol(z)), drop = FALSE]
  model$Precision <- as.numeric(peer::PEER_getEps(fit))
  relevance <- 1 / peer::PEER_getAlpha(fit)[hidden]
  trace <- as.numeric(peer::PEER_getResidualVars(fit))
  if (any(!is.finite(c(scores, weights, relevance, trace, model$Precision))) ||
      any(model$Precision <= 0)) stop("Invalid PEER estimates.")
  projected <- ComputePEERScores(y, z, model)
  out <- AssemblePEERScores(data, input, scores, VarsToReduce, "fit")
  out$Model <- model
  out$ProjectionAgreement <- data.frame(Factor = vars_scores,
    RMSE = sqrt(colMeans((scores - projected)^2)),
    Correlation = vapply(seq_len(numFactors), function(i) {
      if (stats::sd(scores[, i]) == 0 || stats::sd(projected[, i]) == 0) return(NA_real_)
      stats::cor(scores[, i], projected[, i])
    }, numeric(1)))
  out$FactorTable <- data.frame(Factor = vars_scores, Relevance = relevance)
  labels <- vapply(VarsToReduce, function(v) {
    label <- attr(data[[v]], "label", exact = TRUE)
    if (Relabel && length(label) == 1L && !is.na(label) && nzchar(label)) label else v
  }, character(1))
  out$LoadingTable <- data.frame(Variable = VarsToReduce, Label = unname(labels), model$Weights)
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
