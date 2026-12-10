#' Check empirical novelty calibration in a reference-population projection
#'
#' Supply a projection of held-out people from the training population.
#' NoveltyP is a cross-fitted empirical novelty p-value (conformal-style).
#' Reference distances use maps trained without each reference person, whereas
#' projected people use the final full-data map. Split-conformal finite-sample
#' validity is not guaranteed: calibration is empirical. Training people scored
#' against their own reference ranks are not an independent calibration check.
#'
#' @param object A projection with `DataWithClusters$NoveltyP`.
#' @param thresholds Numeric thresholds between zero and one.
#' @return A tibble with `threshold`, `observed_share`, finite-score count `n`,
#'   and exact binomial 95% limits `conf_low` and `conf_high`. Missing scores
#'   are excluded; with no usable scores, shares and limits are missing.
#' @export
CheckNoveltyCalibration <- function(object, thresholds = c(0.001, 0.01, 0.05, 0.10)) {
  p <- .NoveltyCalibrationScores(object)
  if (!is.numeric(thresholds) || any(!is.finite(thresholds)) ||
      any(thresholds < 0 | thresholds > 1)) {
    stop("thresholds must be finite numbers between zero and one.", call. = FALSE)
  }
  n <- length(p)
  counts <- vapply(thresholds, function(x) sum(p <= x), integer(1))
  intervals <- lapply(counts, function(k) if (n) stats::binom.test(k, n)$conf.int else c(NA_real_, NA_real_))
  tibble::tibble(threshold = thresholds, observed_share = if (n) counts / n else rep(NA_real_, length(thresholds)),
    n = rep.int(n, length(thresholds)),
    conf_low = vapply(intervals, `[`, numeric(1), 1L),
    conf_high = vapply(intervals, `[`, numeric(1), 2L))
}

#' Plot empirical novelty calibration
#'
#' The diagonal shows a uniform reference, not a guaranteed calibration law.
#' Discreteness and conservative ties can place the ECDF below the diagonal.
#' @inheritParams CheckNoveltyCalibration
#' @return A ggplot of the empirical CDF of finite NoveltyP values and the diagonal.
#' @seealso [CheckNoveltyCalibration()]
#' @export
PlotNoveltyCalibration <- function(object) {
  p <- .NoveltyCalibrationScores(object)
  df_Calibration <- tibble::tibble(NoveltyP = p)
  plot <- ggplot2::ggplot(df_Calibration, ggplot2::aes(x = .data$NoveltyP)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey50") +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "Novelty p-value", y = "Empirical cumulative share") +
    ggplot2::theme_bw()
  if (length(p)) plot <- plot + ggplot2::stat_ecdf(geom = "step")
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
#' @export
FormatProjectionP <- function(P, PResolution = NA_real_) {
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
