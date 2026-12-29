#' Plot SOM mixture candidate diagnostics without changing candidate selection
#' @param fit_table Candidate table with node and person summaries.
#' @return Faceted ggplot, with ineligible candidates faded and no recommendation highlight.
#' @noRd
.SOMCandidateFitPlot <- function(fit_table, ncol = 1, base_size = 11) {
  if ("MinProfileParticipantProportion" %in% names(fit_table)) {
    fit_table$MinProfileParticipantSharePct <- 100 * fit_table$MinProfileParticipantProportion
  }
  columns <- c(BIC = "BIC (nodes)", AIC = "AIC (nodes)", ICL = "ICL (nodes)",
    LogLik = "LogLik (nodes; higher is better)",
    Entropy = "Node entropy", BoundaryPct = "Boundary % (people)",
    MeanMembershipProb = "Membership probability (people)",
    MinClusterMeanMembershipProb = "Membership probability (people)",
    MinProfileParticipantSharePct = "Smallest cluster (% of people)", StabilityARI_Mean = "Mean ARI")
  columns <- columns[names(columns) %in% names(fit_table)]
  columns <- columns[vapply(fit_table[names(columns)], function(x) any(is.finite(x)), logical(1))]
  df_Plot <- tidyr::pivot_longer(fit_table, dplyr::all_of(names(columns)), names_to = "Series", values_to = "Value")
  df_Plot$Metric <- factor(unname(columns[df_Plot$Series]), levels = unique(unname(columns)))
  df_Plot$Value[df_Plot$Series == "BoundaryPct"] <- 100 * df_Plot$Value[df_Plot$Series == "BoundaryPct"]
  df_Plot$Model <- factor(df_Plot$Model)
  df_Plot$Line <- ifelse(df_Plot$Series == "MinClusterMeanMembershipProb", "Lowest cluster mean", "Mean / metric")
  df_Plot$Alpha <- ifelse(df_Plot$Eligible %in% TRUE, 1, .25)
  df_Plot$Shape <- ifelse(df_Plot$Series == "MinProfileParticipantSharePct" & df_Plot$Flag_SmallCluster %in% TRUE, 1, 16)
  plot <- ggplot2::ggplot(df_Plot, ggplot2::aes(x = .data$Classes, y = .data$Value,
    text = FormatPlotTooltip(Model = .data$Model, Classes = .data$Classes,
      Metric = .data$Series, Value = .data$Value, Eligible = .data$Eligible),
    colour = .data$Model, group = interaction(.data$Model, .data$Series), alpha = .data$Alpha)) +
    ggplot2::geom_line(ggplot2::aes(linetype = .data$Line), alpha = 1) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$Shape)) +
    ggplot2::scale_colour_manual(values = stats::setNames(
      .SciDataColorValues(length(.MclustModelLabels)), names(.MclustModelLabels)),
      name = "Covariance model") + ggplot2::scale_alpha_identity() +
    ggplot2::scale_shape_identity() + ggplot2::scale_linetype_manual(
      values = c(`Mean / metric` = "solid", `Lowest cluster mean` = "dashed"), name = NULL) +
    ggplot2::facet_wrap(~Metric, scales = "free_y", ncol = ncol) + ggplot2::theme_bw(base_size = base_size) +
    ggplot2::labs(x = "Number of clusters", y = NULL, colour = "Covariance model")
  attr(plot, "recommended_height") <- max(4, 1.5 * ceiling(length(unique(df_Plot$Metric)) / ncol) + 1.5)
  plot
}
