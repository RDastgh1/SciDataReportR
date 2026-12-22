#' Arrange feature volcano plots for multiple outcomes
#'
#' @param fits A non-empty named list of volcano results.
#' @param ncol Positive integer number of columns.
#' @param shared_axes Use the union of the displayed x/y ranges for every panel.
#'   FALSE retains each fit's coordinate limits.
#' @param collect_legend Collect compatible legends using patchwork.
#' @return A patchwork of raw-p-value volcano plots. Panel titles use codebook
#'   outcome labels stored by [PlotVolcanoEffects()], falling back to outcome
#'   names for older objects. Requires optional package `patchwork`. No files are saved.
#' @export
PlotVolcanoPanels <- function(fits, ncol, shared_axes = TRUE, collect_legend = TRUE) {
  if (!is.list(fits) || !length(fits) || is.null(names(fits)) || anyNA(names(fits)) ||
      any(!nzchar(names(fits))) || anyDuplicated(names(fits))) stop("Supply a uniquely named list of volcano results.")
  if (!is.numeric(ncol) || length(ncol) != 1 || !is.finite(ncol) || ncol < 1 || ncol != floor(ncol)) {
    stop("`ncol` must be one positive integer.", call. = FALSE)
  }
  if (!is.logical(shared_axes) || length(shared_axes) != 1 || is.na(shared_axes) ||
      !is.logical(collect_legend) || length(collect_legend) != 1 || is.na(collect_legend)) {
    stop("`shared_axes` and `collect_legend` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("`PlotVolcanoPanels()` requires optional package `patchwork`; install.packages('patchwork').", call. = FALSE)
  }
  plots <- lapply(seq_along(fits), function(i) {
    fit <- fits[[i]]
    if (!inherits(fit$RawPPlot, "ggplot")) stop("Every fit must contain a ggplot `RawPPlot`.", call. = FALSE)
    # Panel titles are explicitly requested; labels come from the stored codebook.
    fit$RawPPlot + ggplot2::labs(title = names(fits)[[i]])
  })
  if (shared_axes) {
    ranges <- lapply(plots, function(plot) ggplot2::ggplot_build(plot)$layout$panel_params[[1]])
    x_limits <- range(unlist(lapply(ranges, `[[`, "x.range")), finite = TRUE)
    y_limits <- range(unlist(lapply(ranges, `[[`, "y.range")), finite = TRUE)
    plots <- lapply(plots, function(plot) {
      suppressMessages(plot + ggplot2::coord_cartesian(xlim = x_limits, ylim = y_limits, expand = FALSE))
    })
  }
  patchwork::wrap_plots(plots, ncol = ncol, guides = if (collect_legend) "collect" else "keep")
}
