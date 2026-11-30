#' Keep cluster plot annotations compact, including externally generated panels
#' @param plots A ggplot or nested plot list.
#' @return The same plot data/layers with no subtitle/caption labels. Titles
#'   are kept in full.
#' @noRd
.ClusterCleanPlotLabels <- function(plots) {
  if (inherits(plots, "ggplot")) {
    plots$labels$subtitle <- NULL
    plots$labels$caption <- NULL
    return(plots)
  }
  if (!is.list(plots) || is.data.frame(plots) || inherits(plots, c("plotly", "htmlwidget"))) return(plots)
  lapply(plots, .ClusterCleanPlotLabels)
}
