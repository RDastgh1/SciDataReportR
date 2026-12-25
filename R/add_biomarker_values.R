#' @rdname PlotAnnotations
#' @order 3
#' @export
add_biomarker_values <- function(
    plot,
    value_var = "HeatmapValue",
    digits = 2,
    size = 3,
    color = "black") {

  if (!inherits(plot, "ggplot")) {
    stop("plot must be a ggplot object.", call. = FALSE)
  }

  if (!is.data.frame(plot$data) || !value_var %in% names(plot$data)) {
    stop(
      "Column '", value_var,
      "' was not found in plot$data. Use a heatmap returned by Biomarker_ScreenPerformance().",
      call. = FALSE
    )
  }

  label_data <- plot$data %>%
    dplyr::filter(!is.na(.data[[value_var]])) %>%
    dplyr::mutate(
      .scidr_biomarker_label = sprintf(
        paste0("%.", digits, "f"),
        .data[[value_var]]
      )
    )

  plot +
    ggplot2::geom_text(
      data = label_data,
      ggplot2::aes(label = .data$.scidr_biomarker_label),
      inherit.aes = TRUE,
      size = size,
      color = color
    )
}
