#' Internal categorical prevalence heatmap for Cluster_PlotComposition
#' @param data Input person table.
#' @param variables Categorical variable names.
#' @param cluster Row-aligned numbered cluster assignments.
#' @param positive Optional category to retain; NULL shows every category.
#' @param show_cohort Add the whole-cohort reference column.
#' @param digits Number of displayed percentage decimals.
#' @return A ggplot with a prevalence attribute: Variable, Label, Value,
#'   Cluster, N (non-missing denominator), Prevalence, PresentN and Text.
#' @noRd
.ClusterCompositionHeatmap <- function(data, variables, cluster, positive, show_cohort, digits) {
  if (!is.data.frame(data) || any(!variables %in% names(data))) stop("Variables not found in data.", call. = FALSE)
  if (length(cluster) != nrow(data)) stop("cluster must align with data rows.", call. = FALSE)
  if (length(show_cohort) != 1L || !is.logical(show_cohort) || is.na(show_cohort)) stop("show_cohort must be TRUE or FALSE.")
  if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) || digits != floor(digits) || digits < 0 || digits > 8)
    stop("digits must be an integer from zero to eight.")
  if (!is.null(positive) && (length(positive) != 1L || is.na(positive))) stop("positive must be one non-missing category or NULL.")
  cluster <- ScidrPrepareCategorical(data.frame(cluster = cluster), "cluster", "cluster")$cluster
  levels <- if (is.factor(cluster)) levels(droplevels(cluster)) else as.character(sort(unique(stats::na.omit(cluster))))
  keep <- !is.na(cluster)
  group <- as.character(cluster[keep])
  summary <- dplyr::bind_rows(lapply(variables, function(variable) {
    values <- as.character(data[[variable]][keep])
    category_positive <- if (is.logical(data[[variable]])) "TRUE" else
      if (is.numeric(data[[variable]]) && all(stats::na.omit(data[[variable]]) %in% c(0, 1))) "1" else as.character(positive)
    categories <- if (is.null(positive)) sort(unique(stats::na.omit(values))) else category_positive
    label <- .ClusterVariableLabel(data, variable)
    dplyr::bind_rows(lapply(categories, function(category) {
      dplyr::bind_rows(lapply(c(if (show_cohort) "All", levels), function(level) {
        observed <- values[(if (level == "All") rep(TRUE, length(values)) else group == level) & !is.na(values)]
        tibble::tibble(Variable = variable, Label = label, Value = category, Cluster = level,
          N = as.integer(length(observed)), PresentN = as.integer(sum(observed == category)),
          Prevalence = if (length(observed)) mean(observed == category) else NA_real_)
      }))
    }))
  }))
  if (!nrow(summary)) return(NULL)
  summary$Cluster <- factor(summary$Cluster, levels = c(if (show_cohort) "All", levels))
  summary$Row <- paste(summary$Label, summary$Value, sep = ": ")
  summary$Row <- factor(summary$Row, levels = rev(unique(summary$Row)))
  summary$Text <- ifelse(is.na(summary$Prevalence), "", paste0(
    formatC(100 * summary$Prevalence, format = "f", digits = digits), "%\n(", summary$N, ")"))
  plot <- ggplot2::ggplot(summary, ggplot2::aes(x = .data$Cluster, y = .data$Row, fill = .data$Prevalence,
      text = FormatPlotTooltip(Variable = .data$Row,
        Cluster = .data$Cluster,
        Present = .data$PresentN,
        N = .data$N,
        Prevalence = scales::percent(.data$Prevalence,
        accuracy = 0.1)))) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = .data$Text, colour = .data$Prevalence > .55), size = 3, show.legend = FALSE) +
    ggplot2::scale_fill_gradient(low = "white", high = unname(.SciDataColorValues(1)), limits = c(0, 1),
      labels = scales::label_percent(), na.value = "grey92", name = "Prevalence") +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), na.value = "black") +
    ggplot2::theme_bw() + ggplot2::theme(panel.grid = ggplot2::element_blank()) +
    ggplot2::labs(title = "Category prevalence by cluster", x = NULL, y = NULL)
  if (show_cohort) plot <- plot + ggplot2::geom_vline(xintercept = 1.5, colour = "grey40")
  attr(plot, "prevalence") <- summary
  plot
}
