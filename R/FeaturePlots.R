#' Plot a clustered feature-expression heatmap
#'
#' @param data Wide sample-by-feature data frame.
#' @param variables Feature columns.
#' @param scale_rows Whether to z-score each feature across samples. (The name
#'   follows the heatmap convention in which features are the scaled features.)
#'   Features with no variance are shown as zero.
#' @param codebook Optional codebook.
#' @param sample_id Optional column of unique sample labels. Defaults to the
#'   row names of `data`.
#'
#' @return A ggplot heatmap with samples and features in hierarchical-clustering
#'   order.
#' @export
PlotFeatureHeatmap <- function(data, variables, scale_rows = TRUE, codebook = NULL, sample_id = NULL) {
  if (!is.data.frame(data) || !all(variables %in% names(data))) stop("`variables` must name columns in `data`.", call. = FALSE)
  ValidateFeatureMatrix(data, variables)
  matrix <- as.matrix(data[variables])
  if (anyNA(matrix)) stop("Heatmaps require complete features; address missingness first.", call. = FALSE)
  if (is.null(sample_id)) {
    sample_labels <- rownames(data)
  } else {
    if (!is.character(sample_id) || length(sample_id) != 1 || !sample_id %in% names(data)) stop("`sample_id` must name a column in `data`.", call. = FALSE)
    sample_labels <- as.character(data[[sample_id]])
  }
  if (anyNA(sample_labels) || anyDuplicated(sample_labels)) stop("Sample labels must be unique and non-missing.", call. = FALSE)
  feature_labels <- make.unique(vapply(variables, FeatureDisplayLabel, character(1), data = data, codebook = codebook))
  if (scale_rows) {
    matrix <- scale(matrix)
    matrix[!is.finite(matrix)] <- 0
  }
  order_samples <- if (nrow(matrix) > 1) stats::hclust(stats::dist(matrix))$order else seq_len(nrow(matrix))
  order_features <- if (ncol(matrix) > 1) stats::hclust(stats::dist(t(matrix)))$order else seq_len(ncol(matrix))
  df_plot <- tibble::tibble(
    Sample = factor(rep(sample_labels, times = ncol(matrix)), levels = sample_labels[order_samples]),
    Variable = rep(variables, each = nrow(matrix)),
    Label = factor(rep(feature_labels, each = nrow(matrix)), levels = feature_labels[order_features]),
    Value = as.vector(matrix)
  )
  ggplot2::ggplot(df_plot, ggplot2::aes(x = .data$Label, y = .data$Sample, fill = .data$Value)) + ggplot2::geom_tile() + ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B") + ggplot2::theme_bw() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1)) + ggplot2::labs(x = NULL, y = NULL)
}

#' Plot feature group comparisons
#'
#' @param data Wide sample-by-feature data frame.
#' @param variables Feature columns.
#' @param group_var Grouping column.
#' @param codebook Optional codebook.
#'
#' @return A faceted ggplot.
#' @export
PlotFeatureGroupComparisons <- function(data, variables, group_var, codebook = NULL) {
  if (!group_var %in% names(data)) stop("`group_var` is not available in `data`.", call. = FALSE)
  ValidateFeatureMatrix(data, variables)
  df_long <- tidyr::pivot_longer(data[c(group_var, variables)], cols = dplyr::all_of(variables), names_to = "Variable", values_to = "Value")
  df_long$Label <- vapply(df_long$Variable, FeatureDisplayLabel, character(1), data = data, codebook = codebook)
  ggplot2::ggplot(df_long, ggplot2::aes(x = .data[[group_var]], y = .data$Value, fill = .data[[group_var]])) + ggplot2::geom_boxplot(outlier.alpha = 0.3) + ggplot2::geom_jitter(width = 0.1, alpha = 0.35) + ggplot2::facet_wrap(~Label, scales = "free_y") + ggplot2::theme_bw() + ggplot2::labs(x = FeatureDisplayLabel(group_var, data, codebook)) + ggplot2::theme(legend.position = "none")
}

#' Plot repeated feature measurements or a sampling schedule
#' @param data One row per sample.
#' @param variables Numeric features to display in separate panels.
#' @param id_var,time_var Participant and time column names.
#' @param group_var Optional group column.
#' @param codebook Optional Variable and Label table.
#' @return A trajectory ggplot or a list of sampling and density plots.
#' @export
PlotFeatureTrajectories <- function(data, variables, id_var, time_var, group_var = NULL, codebook = NULL) {
  ValidateFeatureMatrix(data, variables)
  if (!all(c(id_var, time_var, group_var) %in% names(data)) || anyNA(data[[id_var]]))
    stop("Check participant, time and group columns.")
  df_plot <- data.frame(ID = data[[id_var]], Time = data[[time_var]])
  if (!is.null(group_var)) df_plot$Group <- data[[group_var]]
  labels <- make.unique(vapply(variables, FeatureDisplayLabel, character(1), data = data, codebook = codebook))
  df_long <- dplyr::bind_rows(lapply(seq_along(variables), function(i) {
    data.frame(df_plot, Measurement = data[[variables[i]]], Feature = labels[i])
  }))
  p <- ggplot2::ggplot(df_long, ggplot2::aes(.data$Time, .data$Measurement, group = .data$ID)) +
    ggplot2::geom_line(alpha = 0.35) + ggplot2::geom_point(alpha = 0.6) + ggplot2::theme_bw() +
    ggplot2::labs(x = FeatureDisplayLabel(time_var, data, codebook), y = if (length(labels) == 1L) labels[[1]] else NULL)
  if (length(labels) > 1) p <- p + ggplot2::facet_wrap(~Feature, scales = "free_y")
  if (!is.null(group_var)) p <- p + ggplot2::aes(colour = .data$Group) +
    ggplot2::labs(colour = FeatureDisplayLabel(group_var, data, codebook))
  p
}

#' @rdname PlotFeatureTrajectories
#' @export
PlotSamplingSchedule <- function(data, id_var, time_var, group_var = NULL, codebook = NULL) {
  if (!all(c(id_var, time_var, group_var) %in% names(data)) || anyNA(data[[id_var]]))
    stop("Check participant, time and group columns.")
  df_draws <- data
  df_draws$PatientDisplay <- factor(data[[id_var]], levels = rev(unique(data[[id_var]])))
  p <- ggplot2::ggplot(df_draws, ggplot2::aes(x = .data[[time_var]])) +
    ggplot2::theme_minimal() + ggplot2::labs(x = FeatureDisplayLabel(time_var, data, codebook))
  if (!is.null(group_var)) p <- p + ggplot2::aes(colour = .data[[group_var]]) +
    ggplot2::labs(colour = FeatureDisplayLabel(group_var, data, codebook))
  list(sampling = p + ggplot2::geom_point(ggplot2::aes(y = .data$PatientDisplay), na.rm = TRUE) +
         ggplot2::labs(y = "Participant"),
       density = p + ggplot2::geom_density(na.rm = TRUE) + ggplot2::labs(y = "Draw density"))
}
