.CheckNoveltyCalibration <- function(p, thresholds) {
  n <- length(p)
  counts <- vapply(thresholds, function(x) sum(p <= x), integer(1))
  intervals <- lapply(counts, function(k) if (n) stats::binom.test(k, n)$conf.int else c(NA_real_, NA_real_))
  tibble::tibble(threshold = thresholds, observed_share = if (n) counts / n else rep(NA_real_, length(thresholds)),
    n = rep.int(n, length(thresholds)),
    conf_low = vapply(intervals, `[`, numeric(1), 1L),
    conf_high = vapply(intervals, `[`, numeric(1), 2L))
}

#' Check novelty scores in a held-out sample
#'
#' Use participants from the same population who were left out of model fitting.
#' At 0.05 on the x-axis, the curve shows the proportion of participants with
#' `NoveltyP <= 0.05`. The dashed line shows the expected proportion for
#' uniformly distributed p-values. Ties can put the curve below the line.
#'
#' The reference scores come from cross-fitted maps. New participants are
#' scored on the final map, so the observed proportion can differ from the
#' threshold even in the same population.
#'
#' @param ReturnData Deprecated. Use `return_data`.
#' @param object A [Cluster_Project()] result with `DataWithClusters$NoveltyP`.
#' @param thresholds Cutoffs between 0 and 1 for the table. The plot uses all
#'   nonmissing scores regardless of the cutoffs.
#' @param return_data Set to TRUE to return the calibration table with the plot.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly uses the displayed distribution and available summaries. Some custom layers may be omitted.
#'
#' @return A ggplot. With `return_data = TRUE`, a list with `Plot` and
#'   `CalibrationTable`. For each `threshold`, the table gives the proportion
#'   at or below the cutoff (`observed_share`), the number of nonmissing scores
#'   (`n`) and exact binomial 95% confidence limits (`conf_low`, `conf_high`).
#'   If all scores are missing, `n` is zero and the estimates are NA.
#' @export
#' @seealso [Cluster_ExportProbabilities()],
#'   [Cluster_PlotMembershipNovelty()]
Cluster_PlotNoveltyCalibration <- function(object, thresholds = c(0.001, 0.01, 0.05, 0.10),
                                   return_data = FALSE,
    ReturnData = lifecycle::deprecated()) {
  if (lifecycle::is_present(ReturnData)) {
    if (!missing(return_data)) stop("Supply only one of ReturnData and return_data.")
    lifecycle::deprecate_warn("23.0.0", "Cluster_PlotNoveltyCalibration(ReturnData)", "Cluster_PlotNoveltyCalibration(return_data)")
    return_data <- ReturnData
  }
  ReturnData <- return_data
  if (!is.logical(ReturnData) || length(ReturnData) != 1L || is.na(ReturnData)) {
    stop("ReturnData must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(thresholds) || any(!is.finite(thresholds)) ||
      any(thresholds < 0 | thresholds > 1)) {
    stop("thresholds must be finite numbers between zero and one.", call. = FALSE)
  }
  p <- .NoveltyCalibrationScores(object)
  df_Calibration <- tibble::tibble(NoveltyP = p)
  plot <- ggplot2::ggplot(df_Calibration, ggplot2::aes(x = .data$NoveltyP)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey50") +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "Novelty p-value", y = "Empirical cumulative share") +
    ggplot2::theme_bw()
  if (length(p)) plot <- plot + ggplot2::stat_ecdf(geom = "step")
  if (ReturnData) {
    return(list(Plot = plot, CalibrationTable = .CheckNoveltyCalibration(p, thresholds)))
  }
  plot
}

#' Extract finite novelty scores without treating missing people as typical
#' @noRd
.NoveltyCalibrationScores <- function(object) {
  p <- object$DataWithClusters$NoveltyP
  if (!is.numeric(p) || any(is.infinite(p)) || any(p < 0 | p > 1, na.rm = TRUE)) {
    stop("object must contain DataWithClusters$NoveltyP between zero and one (or NA).", call. = FALSE)
  }
  p[is.finite(p)]
}

#' Format p-values at their reporting resolution
#'
#' Keeps numerical p-values separate from presentation. Monte Carlo and
#' permutation values at or below their resolution print as `< resolution`;
#' analytic zeros print as `< 1e-16`. Missing values print as `NA`.
#' @param P Numeric p-values.
#' @param PResolution Smallest reportable value, recycled when scalar; `NA`
#'   for analytic tests or tests without an applicable sampling resolution.
#' @return A character vector. Input p-values are not changed.
#' @noRd



.FormatResampledP <- function(P, PResolution = NA_real_) {
  if (!is.numeric(P) || any(!is.finite(P) & !is.na(P)) || any(P < 0 | P > 1, na.rm = TRUE) ||
      !is.numeric(PResolution) || !length(PResolution) ||
      !length(PResolution) %in% c(1L, length(P)) ||
      any(!is.na(PResolution) & (!is.finite(PResolution) | PResolution <= 0 | PResolution > 1))) {
    stop("Supply p-values in [0, 1] and positive resolutions in (0, 1], or NA.", call. = FALSE)
  }
  resolution <- rep_len(PResolution, length(P))
  Format <- function(x) format(signif(x, 4), trim = TRUE)
  out <- vapply(P, Format, character(1), USE.NAMES = FALSE)
  out[is.na(P)] <- "NA"
  at_floor <- !is.na(P) & is.finite(resolution) & P <= resolution
  out[at_floor] <- paste0("< ", vapply(resolution[at_floor], Format, character(1)))
  out[!is.na(P) & P == 0 & is.na(resolution)] <- "< 1e-16"
  out
}
