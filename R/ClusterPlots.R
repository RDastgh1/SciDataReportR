#' Shared clustering figures
#'
#' @description Figure builders shared by every clustering pipeline in this
#' package. Each `Create*ClusterModel()` and `Project*Cluster()` function stores
#' its figures beside the object they describe, following the layout established
#' by [CreateClusterModel_SOM_MClust()]:
#'
#' \itemize{
#'   \item `plots$fit_plot` reviews candidate solutions across the search grid.
#'   \item `plots` describes the structure of the selected solution.
#'   \item `plots` also describes how well individual
#'     training cases sit inside that structure.
#'   \item `ModelFit$plots` describes membership confidence.
#'   \item `Stability$plots` describes 90% subsample reproducibility.
#'   \item `ProjectionFit$plots` describes how projected cases compare with the
#'     frozen training reference.
#' }
#'
#' Candidate review is in `plots$fit_plot`; a figure lives next to the table
#' it summarises so that the object stays self-describing.
#' @noRd
#' @name ClusterPlots
NULL

#' Plot training cluster recovery after masking variables
#'
#' @description Check whether participants stay in the same cluster when
#' one or more measurements are left out.
#'
#' @section Reading the plot:
#' Suppose 100 participants were originally in cluster 2. When CRP is
#' left out, 85 stay in cluster 2 and 10 move into it from other clusters.
#'
#' * **Recall** is the proportion of the original members who stayed in the
#'   cluster. In this example, recall is 85/100 (85%).
#' * **Precision** is the proportion of the new membership that came from
#'   the original cluster. Here, precision is 85/95 (89.5%). If nobody is
#'   assigned to a cluster, its precision is undefined and the bar is omitted.
#'
#' The dashed line is the minimum recall used to flag a cluster as reliable
#' (default 80%). Each panel shows a different set of missing measurements.
#' The comparison uses training participants or a simulated reference for
#' a shared model. It measures agreement with the full set of measurements.
#'
#' @param object A projection with one or more missingness patterns, or a model
#'   with exactly one prepared mask.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A ggplot showing per-cluster recall and precision, with the recovery
#'   threshold, faceted by pattern when needed.
#' @export
#' @seealso [Cluster_Project()],
#'   [Cluster_CreateShareableModel()],
#'   [Cluster_PrepareMask()]
Cluster_PlotMaskRecovery <- function(object) {
  check <- object$ProjectionFit$mask_check
  if (is.null(check) && length(object$MaskedProjectionCache) == 1L)
    check <- object$MaskedProjectionCache[[1L]]$mask_check
  if (is.null(check)) stop("No unique masked recovery check; pass a masked projection or a model with one prepared mask.", call. = FALSE)
  df_Plot <- tidyr::pivot_longer(check$by_cluster, cols = dplyr::all_of(c("Recall", "Precision")),
    names_to = "Metric", values_to = "Proportion")
  plot <- ggplot2::ggplot(df_Plot, ggplot2::aes(x = factor(.data$Cluster), y = .data$Proportion, fill = .data$Metric,
    text = FormatPlotTooltip(Cluster = .data$Cluster, Metric = .data$Metric,
      Proportion = scales::percent(.data$Proportion, accuracy = 0.1)))) +
    ggplot2::geom_col(position = "dodge", na.rm = TRUE) +
    ggplot2::geom_hline(yintercept = check$threshold, linetype = "dashed") +
    .SciDataFillScale() + ggplot2::theme_bw() +
    ggplot2::scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(round(100 * x), "%")) +
    ggplot2::labs(x = "Cluster", y = "Reference recovery", fill = NULL)
  if ("Pattern" %in% names(df_Plot)) plot <- plot + ggplot2::facet_wrap(~ Pattern)
  plot
}

.ClusterVariableLabel <- function(data, variable, codebook = NULL) {
  if (!is.null(codebook) && all(c("Variable", "Label") %in% names(codebook))) {
    match_row <- codebook$Label[codebook$Variable == variable]
    if (length(match_row) && !is.na(match_row[[1]]) && nzchar(match_row[[1]])) {
      return(as.character(match_row[[1]]))
    }
  }
  if (!variable %in% names(data)) return(variable)
  variable_label <- attr(data[[variable]], "label", exact = TRUE)
  if (is.null(variable_label) || !length(variable_label) ||
      is.na(variable_label[[1]]) || !nzchar(as.character(variable_label[[1]]))) {
    variable
  } else {
    as.character(variable_label[[1]])
  }
}

.ClusterMetricLabel <- function(values) {
  labels <- gsub("([a-z0-9])([A-Z])", "\\1 \\2", values)
  labels <- gsub("_", " ", labels)
  gsub("A[hH][pP]", "AHP", labels)
}

# Reported information criteria use -2 log-likelihood plus penalties;
# backend objects retain their original conventions.
.ClusterMetricDirections <- c(
  BIC = "lower", AIC = "lower", AWE = "lower", CAIC = "lower", CLC = "lower", KIC = "lower",
  SABIC = "lower", ICL = "lower", LogLik = "higher", Entropy = "higher",
  WSS = "lower", Silhouette = "higher", CalinskiHarabasz = "higher",
  Persistence = "higher", MeanMembershipProbability = "higher",
  NoiseProportion = "lower", AverageSilhouette = "higher",
  MeanMedoidDistance = "lower", MinClusterN = "higher", MinClassN = "higher",
  SizeBalance = "higher", ReproducibilityScore = "higher",
  MaxUncertainty = "lower", PosteriorMean = "higher",
  StabilityARI_Mean = "higher",
  StabilityARI_P05 = "higher", StabilityARI_NonBoundary = "higher",
  StabilityARI_NonBoundary_P05 = "higher",
  BoundaryParticipantProportion = "lower",
  MaxClusterBoundaryProportion = "lower", BoundaryPct = "lower")

# Display names for review panels and table headers. Other metrics fall back on
# .ClusterMetricLabel(). BoundaryPct is stored as a share and displayed as a
# percentage; BLRTPValue is displayed as -log10(p).
.ClusterMetricDisplayNames <- c(
  BoundaryPct = "Boundary %",
  StabilityARI_Mean = "Mean ARI across refits",
  BLRTPValue = "Bootstrap likelihood-ratio test p-value (\u2212log10 scale)")

.ClusterMetricDisplay <- function(metrics) {
  metrics <- as.character(metrics)
  labels <- .ClusterMetricLabel(metrics)
  named <- metrics %in% names(.ClusterMetricDisplayNames)
  labels[named] <- .ClusterMetricDisplayNames[metrics[named]]
  labels
}

# SOM review includes selection criteria and display-only diagnostics.
# ICL and LogLik do not enter the composite index. Other pipelines keep
# their generic review metrics.
.SOMReviewMetrics <- c("BIC", "AIC", "ICL", "LogLik", "Entropy", "BoundaryPct",
  "MeanMembershipProb", "MinClusterMeanMembershipProb", "MinProfileParticipantN", "StabilityARI_Mean",
  # Plotted only when mixture_bootstrap_n > 0; otherwise the column is all NA and dropped
  "BLRTPValue")
.ClusterGenericReviewMetrics <- c(
  "BIC", "ICL", "AIC", "LogLik", "Entropy", "WSS", "Silhouette",
  "CalinskiHarabasz", "Persistence", "MeanMembershipProbability",
  "NoiseProportion", "AverageSilhouette", "MeanMedoidDistance",
  "MinClusterN", "MinClassN", "SizeBalance", "ReproducibilityScore",
  "MaxUncertainty")

# A SOM + Mclust candidate table, recognised by its mixture-support columns when
# it has lost the attributes its pipeline recorded (for example after
# dplyr::bind_rows() across grids).
.IsSOMMixtureFitTable <- function(fit_table) {
  all(c("SupportStatus", "MixtureNodes", "BIC", "Classes") %in% names(fit_table))
}

.ClusterReviewMetrics <- function(fit_table) {
  recorded <- attr(fit_table, "ReviewMetrics", exact = TRUE)
  if (length(recorded)) return(recorded)
  if (.IsSOMMixtureFitTable(fit_table)) return(.SOMReviewMetrics)
  .ClusterGenericReviewMetrics
}

# Fit tables are stored in different places by different pipelines; accept the
# fitted model wherever a fit table is expected.
.ClusterFitTableFrom <- function(x) {
  if (is.data.frame(x)) return(x)
  if (is.list(x)) {
    if (identical(class(x)[[1]], "Pipeline_SOM_MClust") &&
        is.data.frame(x$ModelInfo_MClust$fit_table)) {
      return(x$ModelInfo_MClust$fit_table)
    }
    for (slot in unique(c(.ClusterNativeInfo(x), "ModelInfo", grep("^ModelInfo_", names(x), value = TRUE)))) {
      if (is.data.frame(x[[slot]]$fit_table)) return(x[[slot]]$fit_table)
    }
  }
  stop("Supply a candidate fit table or a fitted model from a CreateClusterModel_*() function.",
    call. = FALSE)
}

.SetClusterMetricDirection <- function(fit_table, higher = character(),
    lower = character()) {
  direction <- attr(fit_table, "MetricDirection", exact = TRUE)
  if (is.null(direction)) direction <- character()
  direction[higher] <- "higher"
  direction[lower] <- "lower"
  attr(fit_table, "MetricDirection") <- direction
  fit_table
}

# Fixed directions, then the fit table's recorded directions, then any explicit
# override. Metrics with no known direction return NA. A SOM mixture table
# without recorded directions still uses tidyLPA's lower-is-better BIC.
.ClusterMetricDirection <- function(metrics, fit_table = NULL,
    direction = NULL) {
  known <- .ClusterMetricDirections
  recorded <- attr(fit_table, "MetricDirection", exact = TRUE)
  if (!length(recorded) && .IsSOMMixtureFitTable(fit_table)) {
    recorded <- c(BIC = "lower")
  }
  if (length(recorded)) known[names(recorded)] <- recorded
  if (length(direction)) {
    if (is.null(names(direction)) || any(!direction %in% c("higher", "lower"))) {
      stop("metric_direction must be a named vector of \"higher\" or \"lower\".")
    }
    known[names(direction)] <- direction
  }
  unname(known[metrics])
}

.ClusterMetricDirectionLabel <- function(metrics, fit_table = NULL,
    direction = NULL) {
  metrics <- as.character(metrics)
  preferred <- .ClusterMetricDirection(metrics, fit_table, direction)
  labels <- .ClusterMetricDisplay(metrics)
  ifelse(is.na(preferred), labels,
    paste0(labels, " (", preferred, " is better)"))
}

# Clusters are integers internally, with 0 reserved for the density-based noise
# group. Display always separates noise so a reader never mistakes it for a
# phenotype.
.ClusterFactor <- function(cluster, noise_label = 0L) {
  values <- as.character(cluster)
  levels_present <- sort(unique(values[!is.na(values)]))
  if (!is.null(noise_label) && as.character(noise_label) %in% levels_present) {
    levels_present <- c(
      setdiff(levels_present, as.character(noise_label)),
      as.character(noise_label))
  }
  labels <- levels_present
  if (!is.null(noise_label)) {
    labels[levels_present == as.character(noise_label)] <- "Noise"
  }
  factor(values, levels = levels_present, labels = labels)
}

.ClusterOccupancyTable <- function(cluster, noise_label = 0L) {
  df_Cluster <- dplyr::tibble(Cluster = .ClusterFactor(cluster, noise_label))
  df_Cluster %>%
    dplyr::filter(!is.na(.data$Cluster)) %>%
    dplyr::count(.data$Cluster, name = "n") %>%
    dplyr::mutate(
      Proportion = .data$n / sum(.data$n),
      Label = paste0(.data$n, " (", sprintf("%.0f%%", 100 * .data$Proportion), ")"))
}

# One colour assignment for every cluster figure, so a cluster keeps the same
# colour across the occupancy, silhouette, map, and composition views. A
# density-based noise group is held out in grey rather than taking a cluster
# colour of its own.
#
# Noise is matched by prefix, not equality: Cluster_PlotMap() rewrites its
# levels to "Noise (n = 12, 10%)" before the scale sees them, and an equality
# test would silently give noise a real cluster colour and shift every other
# cluster by one.
.ClusterPalette <- function(cluster) {
  cluster_levels <- levels(as.factor(cluster))
  is_noise <- startsWith(cluster_levels, "Noise")
  fixed <- stats::setNames(
    rep("grey60", sum(is_noise)), cluster_levels[is_noise])
  .SciDataNamedValues(cluster_levels, fixed = if (length(fixed)) fixed)
}

# Passing a column that does not exist yields NULL, and an empty palette then
# fails much later inside ggplot with "Insufficient values in manual scale",
# which points at the scale rather than at the caller. Fail here instead.
.ClusterScaleValues <- function(cluster, call_name) {
  values <- .ClusterPalette(cluster)
  if (!length(values)) {
    stop(
      call_name, "() received no cluster levels. This usually means the ",
      "cluster column named in the call does not exist on that data frame.",
      call. = FALSE
    )
  }
  values
}

.ClusterFillScale <- function(cluster, ...) {
  ggplot2::scale_fill_manual(
    values = .ClusterScaleValues(cluster, ".ClusterFillScale"), ...)
}

.ClusterColourScale <- function(cluster, ...) {
  ggplot2::scale_colour_manual(
    values = .ClusterScaleValues(cluster, ".ClusterColourScale"), ...)
}

#' Plot a per-cluster diagnostic value
#'
#' @description Boxplot of any per-participant diagnostic (posterior
#' probability, distance to centroid, outlier score) split by cluster.
#' @param individual Per-participant diagnostic table containing `Cluster`.
#' @param value Diagnostic column name.
#' @param title Optional plot title.
#' @param noise_label Cluster value treated as noise, or `NULL` to disable.
#' @return A `ggplot` object.
#' @noRd
PlotClusterDiagnostic <- function(individual, value, title = NULL,
    noise_label = 0L) {
  df_Plot <- dplyr::filter(
    individual, !is.na(.data$Cluster), is.finite(.data[[value]]))
  df_Plot$.ClusterDisplay <- .ClusterFactor(df_Plot$Cluster, noise_label)
  value_label <- .ClusterMetricLabel(value)
  ggplot2::ggplot(
    df_Plot,
    ggplot2::aes(x = .data$.ClusterDisplay, y = .data[[value]])) +
    ggplot2::geom_boxplot() + ggplot2::theme_bw() +
    ggplot2::labs(
      title = if (is.null(title)) paste(value_label, "by cluster") else title,
      x = "Cluster", y = value_label)
}

# A compact distance diagnostic. The dashed line is the frozen upper training
# quantile used to triage projected cases; it is not a cluster boundary.
.ClusterDistancePlots <- function(individual, value, value_label,
    cutoff = NULL, prefix = "Training", noise_label = 0L) {
  df_Plot <- dplyr::filter(individual, is.finite(.data[[value]]))
  if (!nrow(df_Plot)) return(list())
  df_Plot$.ClusterDisplay <- .ClusterFactor(df_Plot$Cluster, noise_label)
  cutoff_layer <- function(plot, vertical) {
    if (is.null(cutoff) || !is.finite(cutoff)) return(plot)
    plot + (if (vertical) {
      ggplot2::geom_vline(
        xintercept = cutoff, linetype = "dashed", color = "#C92A2A")
    } else {
      ggplot2::geom_hline(
        yintercept = cutoff, linetype = "dashed", color = "#C92A2A")
    })
  }
  p_hist <- cutoff_layer(
    ggplot2::ggplot(df_Plot, ggplot2::aes(x = .data[[value]])) +
      ggplot2::geom_histogram(bins = 30, fill = "#3B5BDB") +
      ggplot2::theme_bw() +
      ggplot2::labs(
        title = paste(prefix, tolower(value_label)),

        x = value_label, y = "Count"),
    vertical = TRUE)
  list(distance_hist = p_hist)
}

# `bounded` says whether the diagnostic is a probability. Only a probability may
# be pinned to a 0-1 axis: the distance margins and nearest-core distances that
# also arrive here are unbounded, and fixing the axis silently discarded almost
# every point instead of showing the distribution.
.ClusterConfidencePlots <- function(individual, value, value_label,
    threshold = NULL, prefix = "Training", noise_label = 0L, bounded = TRUE) {
  df_Plot <- dplyr::filter(
    individual, !is.na(.data$Cluster), is.finite(.data[[value]]))
  if (!nrow(df_Plot)) return(list())
  df_Plot$.ClusterDisplay <- .ClusterFactor(df_Plot$Cluster, noise_label)
  p_density <- ggplot2::ggplot(
    df_Plot, ggplot2::aes(x = .data[[value]])) +
    ggplot2::geom_density(fill = "darkblue", alpha = 0.7) +
    ggplot2::facet_wrap(~.ClusterDisplay, scales = "free_y", nrow = 1) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = paste("Density of", tolower(value_label), "by cluster"),
      x = value_label, y = "Density")
  if (isTRUE(bounded)) {
    p_density <- p_density + ggplot2::scale_x_continuous(
      limits = c(0, 1), breaks = seq(0, 1, 0.25))
  }
  if (!is.null(threshold) && is.finite(threshold)) {
    p_density <- p_density + ggplot2::geom_vline(
      xintercept = threshold, linetype = "dashed", color = "#C92A2A")
  }
  list(confidence_density = p_density)
}

#' Plot a two-dimensional cluster review map
#'
#' @description Cluster assignments in a two-dimensional review space. The
#' space is frozen at training time and reused for projection so training and
#' projected cases are directly comparable. It is a display space only and does
#' not affect the clustering itself.
#' @param data Data frame containing coordinates and a cluster column.
#' @param x,y Coordinate variable names.
#' @param ClusterVar Cluster column name.
#' @param centroids Optional data frame of centroid coordinates in the same two
#'   columns, overlaid as crosses.
#' @param title,xlab,ylab Plot annotations.
#' @param noise_label Cluster value treated as noise, or `NULL` to disable.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' For supported tile layers, ggiraph keeps labels aligned with cells. Other layouts use Plotly.
#'
#' @return A `ggplot` object.
#' @export
#' @seealso [Cluster_PlotComposition()],
#'   [Cluster_PlotSilhouette()],
#'   [Cluster_PlotSplits()]
Cluster_PlotMap <- function(data, x, y, ClusterVar = "Cluster",
    centroids = NULL, title = "Cluster review map",
    xlab = NULL, ylab = NULL, noise_label = 0L) {
  df_Plot <- data
  df_Plot$.ClusterDisplay <- .ClusterFactor(df_Plot[[ClusterVar]], noise_label)
  counts <- table(df_Plot$.ClusterDisplay)
  levels(df_Plot$.ClusterDisplay) <- paste0(
    names(counts), " (n = ", as.integer(counts), ", ",
    sprintf("%.0f%%", 100 * as.integer(counts) / sum(counts)), ")")
  plot <- ggplot2::ggplot(
    df_Plot,
    ggplot2::aes(
      x = .data[[x]], y = .data[[y]], color = .data$.ClusterDisplay,
      text = FormatPlotTooltip(Cluster = .data$.ClusterDisplay, X = .data[[x]], Y = .data[[y]]))) +
    ggplot2::geom_point(alpha = 0.75) +
    .ClusterColourScale(df_Plot$.ClusterDisplay) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = title,  color = "Cluster",
      x = if (is.null(xlab)) .ClusterVariableLabel(data, x) else xlab,
      y = if (is.null(ylab)) .ClusterVariableLabel(data, y) else ylab)
  if (!is.null(centroids) && nrow(centroids)) {
    plot <- plot + ggplot2::geom_point(
      data = centroids,
      ggplot2::aes(x = .data[[names(centroids)[[1]]]],
                   y = .data[[names(centroids)[[2]]]]),
      inherit.aes = FALSE, shape = 4, size = 4, stroke = 1.2, color = "black")
  }
  plot
}

# A frozen PCA gives every numeric method the same kind of two-dimensional
# review space the SOM grid gives the SOM pipeline, and new cases can be placed
# in it without refitting.
.ClusterReviewSpace <- function(X) {
  if (is.null(X) || ncol(X) < 2L || nrow(X) < 3L) return(NULL)
  fit <- tryCatch(
    stats::prcomp(X, center = TRUE, scale. = FALSE, rank. = 2L),
    error = function(e) NULL)
  if (is.null(fit) || ncol(fit$rotation) < 2L) return(NULL)
  variance <- fit$sdev^2
  list(prcomp = fit,
       variance_explained = variance[1:2] / sum(variance))
}

.ClusterReviewCoordinates <- function(review_space, X) {
  if (is.null(review_space) || is.null(X) || !nrow(X)) return(NULL)
  coordinates <- as.data.frame(
    stats::predict(review_space$prcomp, newdata = X)[, 1:2, drop = FALSE])
  names(coordinates) <- c("ReviewDimension1", "ReviewDimension2")
  coordinates
}

.ClusterReviewAxisLabels <- function(review_space) {
  if (is.null(review_space$variance_explained)) {
    return(c("Training PC1", "Training PC2"))
  }
  paste0("Training PC", 1:2, " (",
         sprintf("%.0f%%", 100 * review_space$variance_explained), " variance)")
}

.ClusterSeparationMap <- function(review_space, X, cluster, centers = NULL,
    prefix = "Training", noise_label = 0L) {
  coordinates <- .ClusterReviewCoordinates(review_space, X)
  if (is.null(coordinates)) return(NULL)
  coordinates$Cluster <- cluster
  centroid_coordinates <- if (is.null(centers)) NULL else
    .ClusterReviewCoordinates(review_space, centers)
  axis_labels <- .ClusterReviewAxisLabels(review_space)
  Cluster_PlotMap(
    coordinates, "ReviewDimension1", "ReviewDimension2", "Cluster",
    centroids = centroid_coordinates,
    title = paste(prefix, "cluster review map"),

    xlab = axis_labels[[1]], ylab = axis_labels[[2]],
    noise_label = noise_label)
}

#' Plot a silhouette profile
#'
#' @description The classic silhouette profile: one bar per observation, sorted
#' within cluster, with the average silhouette width marked. Bars near zero or
#' below sit closer to a neighbouring cluster than their own.
#' @param silhouette A `cluster::silhouette()` object or a matrix with
#'   `cluster`, `neighbor`, and `sil_width` columns.
#' @param title Plot title.
#' @details Silhouette bars are sorted within clusters; the dashed line is the
#'   mean silhouette width. Confidence figures show a curve only when enough
#'   distinct probabilities exist; near-constant values are shown as points.
#' @param observation_unit Label for the observations represented by bars;
#'   defaults to `"Participant"`. Use `"SOM node"` for node clustering.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A `ggplot` object, or `NULL` when silhouette widths are unavailable.
#' @export
#' @seealso [Cluster_PlotComposition()],
#'   [Cluster_PlotMap()],
#'   [Cluster_PlotSplits()]
Cluster_PlotSilhouette <- function(silhouette, title = "Silhouette profile",
    observation_unit = "Participant") {
  if (is.null(silhouette)) return(NULL)
  df_Silhouette <- as.data.frame(unclass(silhouette))
  if (!all(c("cluster", "sil_width") %in% names(df_Silhouette))) return(NULL)
  df_Silhouette <- df_Silhouette[is.finite(df_Silhouette$sil_width), , drop = FALSE]
  if (!nrow(df_Silhouette)) return(NULL)
  df_Silhouette$Cluster <- .ClusterFactor(df_Silhouette$cluster, NULL)
  df_Silhouette <- df_Silhouette[
    order(df_Silhouette$Cluster, -df_Silhouette$sil_width), , drop = FALSE]
  df_Silhouette$Order <- seq_len(nrow(df_Silhouette))
  average_width <- mean(df_Silhouette$sil_width)
  cluster_means <- df_Silhouette %>%
    dplyr::group_by(.data$Cluster) %>%
    dplyr::summarise(
      MeanWidth = mean(.data$sil_width), n = dplyr::n(), .groups = "drop")
  ggplot2::ggplot(
    df_Silhouette,
    ggplot2::aes(x = .data$Order, y = .data$sil_width, fill = .data$Cluster,
      text = FormatPlotTooltip(Cluster = .data$Cluster, Silhouette = .data$sil_width))) +
    ggplot2::geom_col(width = 1) +
    .ClusterFillScale(df_Silhouette$Cluster) +
    ggplot2::geom_hline(
      yintercept = average_width, linetype = "dashed", color = "#C92A2A") +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3) +
    ggplot2::coord_flip() +
    ggplot2::scale_x_reverse() +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank()) +
    ggplot2::labs(
      title = title,

      x = observation_unit, y = "Silhouette width", fill = "Cluster")
}

.GroupProfileTable <- function(data, variable_labels, group_var, variables, statistic, codebook) {
  if (is.null(data)) return(NULL)
  if (!is.data.frame(data) && !is.matrix(data)) stop("Supply a matrix or data frame.")
  if (!nrow(data)) return(NULL)
  df_Data <- as.data.frame(data, check.names = FALSE)
  if (anyDuplicated(names(df_Data))) stop("Supply distinct column names.")
  if (!is.null(group_var)) ScidrValidateVariable(df_Data, group_var, "group_var")
  if (is.null(variables)) variables <- setdiff(names(df_Data), group_var)
  ScidrValidateVariables(df_Data, variables, "variables")
  df_Data <- .ScoreOrdinals(df_Data, variables)
  if (!length(variables) || any(variables %in% group_var) ||
      !all(vapply(df_Data[variables], is.numeric, logical(1)))) {
    stop("Select numeric measurement columns with variables.")
  }
  Label <- function(vars) {
    labels <- unname(ScidrDisplayLabels(df_Data, vars))
    if (!is.null(codebook)) {
      if (!all(c("Variable", "Label") %in% names(codebook))) stop("Supply Variable and Label in codebook.")
      text <- as.character(codebook$Label[match(vars, codebook$Variable)])
      use <- !is.na(text) & nzchar(text)
      labels[use] <- text[use]
    }
    labels
  }
  if (is.null(variable_labels)) variable_labels <- Label(variables)
  if (length(variable_labels) != length(variables) || anyNA(variable_labels)) stop("Supply one label per measurement.")
  if (is.null(group_var)) {
    groups <- rownames(df_Data)
    values <- as.matrix(df_Data[variables])
    group_title <- "Group"
  } else {
    group <- df_Data[[group_var]]
    groups <- if (is.factor(group)) levels(droplevels(group)) else unique(as.character(group[!is.na(group)]))
    if (!length(groups)) stop("No observed groups.")
    SummaryFun <- switch(statistic, mean = mean, median = stats::median)
    values <- matrix(NA_real_, length(groups), length(variables))
    for (i in seq_along(groups)) {
      rows <- which(as.character(group) == groups[i])
      values[i, ] <- vapply(df_Data[rows, variables, drop = FALSE], function(z) {
        if (all(is.na(z))) NA_real_ else SummaryFun(z, na.rm = TRUE)
      }, numeric(1))
    }
    group_title <- Label(group_var)
  }
  if (!any(is.finite(values)) || any(is.infinite(values))) stop("Supply finite measurements.")
  df_Long <- data.frame(Group = factor(rep(groups, times = length(variables)), levels = groups),
    Variable = factor(rep(variables, each = length(groups)), levels = variables,
      labels = make.unique(as.character(variable_labels))), Value = as.vector(values))
  attr(df_Long, "group_title") <- group_title
  df_Long
}

#' Plot group summaries as a heatmap
#'
#' Supply one row per group, or specify a grouping variable to calculate
#' means or medians from individual observations. Use measures on a comparable
#' scale. The heatmap uses the original measurement scale.
#' @param data Numeric matrix or data frame. Row names identify groups when
#'   group_var is omitted.
#' @param group_var Optional grouping column. Rows without a group are excluded.
#' @param variables Measurement names. Defaults to all columns except group_var.
#'   Ordered measurements use level ranks (1, 2, 3, ...).
#' @param statistic Group summary, "mean" or "median". Missing measurements are
#'   excluded separately for each group and variable.
#' @param codebook Optional data frame with Variable and Label columns.
#' @param variable_labels Optional display labels in measurement order.
#' @param group_label Optional group axis or legend title.
#' @param title,value_label Plot title and measurement label.
#' @param cluster_rows,cluster_columns Use hierarchical clustering to place
#'   groups or measurements with similar profiles next to each other. This changes
#'   the order of the rows or columns and keeps all groups separate.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' For supported tile layers, ggiraph keeps labels aligned with cells. Other layouts use Plotly.
#'
#' @return A ggplot, or NULL for empty input.
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' vars_Selected <- c("tau", "p_tau", "Osteopontin", "Ab_42", "Apolipoprotein_E")
#' df_All[vars_Selected] <- lapply(df_All[vars_Selected], function(x) as.numeric(scale(x)))
#' PlotGroupHeatmap(df_All, group_var = "Genotype", variables = vars_Selected,
#'                  codebook = SampleVariableTypes, value_label = "Mean Z-score",
#'                  cluster_rows = TRUE, cluster_columns = TRUE)
#' @export
#'
#' @section Reading the plot:
#' * **Rows** show groups.
#' * **Columns** show measurements.
#' * **Color** shows the group summary or the supplied matrix value.
#' * **Shape and size** are fixed for the tiles.
#' * **Missing cells**. A missing summary means there was no usable value for that
#'   group and measurement.
#' @seealso [AssemblePlots()],
#'   [PlotGroupBoxplot()],
#'   [PlotSpiderChart()]
PlotGroupHeatmap <- function(data, variable_labels = NULL,
    title = NULL, value_label = NULL,
    cluster_rows = FALSE, cluster_columns = FALSE,
    group_var = NULL, variables = NULL, statistic = c("mean", "median"),
    codebook = NULL, group_label = NULL) {
  statistic <- match.arg(statistic)
  df_Long <- .GroupProfileTable(data, variable_labels, group_var, variables, statistic, codebook)
  if (is.null(group_label)) group_label <- attr(df_Long, "group_title")
  if (is.null(value_label)) value_label <- if (is.null(group_var)) "Value" else tools::toTitleCase(statistic)
  if (is.null(df_Long)) return(NULL)
  AxisOrder <- .OrderHeatmapAxes(
    df_Long, row_id = "Group", column_id = "Variable", value = "Value",
    cluster_rows = cluster_rows, cluster_columns = cluster_columns
  )
  df_Long$GroupOrder <- factor(df_Long$Group, levels = rev(AxisOrder$rows))
  df_Long$VariableOrder <- factor(df_Long$Variable, levels = AxisOrder$columns)
  limit <- max(abs(df_Long$Value), na.rm = TRUE)
  if (limit == 0) limit <- 1
  plot <- ggplot2::ggplot(
    df_Long,
    ggplot2::aes(x = .data$VariableOrder, y = .data$GroupOrder, fill = .data$Value,
      text = FormatPlotTooltip(Group = .data$GroupOrder, Variable = .data$VariableOrder,
        Value = .data$Value))) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(
      low = "#1864AB", mid = "white", high = "#C92A2A", midpoint = 0,
      limits = c(-limit, limit)) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(
      title = title, x = "Variable", y = group_label, fill = value_label)
  attr(plot, "AxisOrder") <- AxisOrder
  plot
}

# Used by fitted models to display their centre profiles.
PlotGroupProfiles <- function(data, variable_labels = NULL,
    title = NULL, value_label = NULL,
    group_var = NULL, variables = NULL, statistic = c("mean", "median"),
    codebook = NULL, group_label = NULL) {
  statistic <- match.arg(statistic)
  df_Long <- .GroupProfileTable(data, variable_labels, group_var, variables, statistic, codebook)
  if (is.null(group_label)) group_label <- attr(df_Long, "group_title")
  if (is.null(value_label)) value_label <- if (is.null(group_var)) "Value" else tools::toTitleCase(statistic)
  if (is.null(df_Long)) return(NULL)
  ggplot2::ggplot(
    df_Long,
    ggplot2::aes(
      x = .data$Variable, y = .data$Value, color = .data$Group,
      group = .data$Group)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, color = "grey50") +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(
      title = title, x = "Variable", y = value_label, color = group_label)
}

#' Plot categorical composition by cluster
#'
#' @description Compare the distribution of categorical variables across clusters. Use
#' the group sizes to check how many participants each proportion
#' represents.
#' @param data Data frame containing the categorical variables.
#' @param variables Categorical variable names.
#' @param cluster Cluster assignment vector aligned to `data`.
#' @param facet_by Whether stacked-bar facets represent categorical variables
#'   (the default) or clusters.
#' @param style Either `"stacked"` for composition bars or `"enrichment"` for
#'   a cluster-first heatmap of percentage-point differences from the cohort,
#'   or "heatmap" for category prevalence (including a cohort reference).
#' @param positive For heatmap only, retain one category (for example "Yes",
#'   TRUE or 1); logical and binary numeric variables always use TRUE and 1
#'   when selecting positive categories. NULL shows every observed category.
#' @param show_cohort For heatmap, include the whole clustered cohort (default TRUE).
#' @param digits Decimal places for heatmap percentages (default 0).
#' @details Heatmap prevalence uses the non-missing denominator per variable
#'   and cluster; cell text shows percentage and denominator. The prevalence
#'   attribute retains Variable, Label, Value, Cluster, N, PresentN and Prevalence.
#'   Enrichment colours show percentage-point differences from the cohort;
#'   text shows within-cluster percentages. Noise 0 remains a numbered label.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A `ggplot` object, or `NULL` when no categorical variables are given.
#' @export
#' @seealso [Cluster_PlotMap()],
#'   [Cluster_PlotSilhouette()],
#'   [Cluster_PlotSplits()]
Cluster_PlotComposition <- function(data, variables, cluster,
    facet_by = c("variable", "cluster"), style = c("stacked", "enrichment", "heatmap"), positive = NULL,
    show_cohort = TRUE, digits = 0L) {
  if (!length(variables)) return(NULL)
  facet_by <- match.arg(facet_by)
  style <- match.arg(style)
  if (style == "heatmap") return(.ClusterCompositionHeatmap(data, variables, cluster, positive, show_cohort, digits))
  df_Categorical <- dplyr::bind_rows(lapply(variables, function(variable) {
    dplyr::tibble(
      Cluster = .ClusterFactor(cluster, NULL),
      Variable = .ClusterVariableLabel(data, variable),
      Value = sub("^.*: ", "", as.character(data[[variable]])))
  })) %>%
    dplyr::filter(!is.na(.data$Cluster), !is.na(.data$Value)) %>%
    dplyr::count(.data$Cluster, .data$Variable, .data$Value) %>%
    dplyr::group_by(.data$Cluster, .data$Variable) %>%
    dplyr::mutate(Proportion = .data$n / sum(.data$n)) %>%
    dplyr::ungroup()
  if (!nrow(df_Categorical)) return(NULL)
  if (identical(style, "enrichment")) {
    overall <- df_Categorical %>%
      dplyr::group_by(.data$Variable, .data$Value) %>%
      dplyr::summarise(n = sum(.data$n), .groups = "drop") %>%
      dplyr::group_by(.data$Variable) %>%
      dplyr::mutate(OverallProportion = .data$n / sum(.data$n)) %>%
      dplyr::ungroup() %>%
      dplyr::select(-"n")
    df_Categorical <- df_Categorical %>%
      dplyr::left_join(overall, by = c("Variable", "Value")) %>%
      dplyr::mutate(
        Enrichment = .data$Proportion - .data$OverallProportion,
        Category = paste0(.data$Variable, ": ", .data$Value)) %>%
      dplyr::group_by(.data$Cluster) %>%
      dplyr::arrange(dplyr::desc(abs(.data$Enrichment)), .by_group = TRUE) %>%
      dplyr::mutate(Category = factor(.data$Category, levels = rev(unique(.data$Category)))) %>%
      dplyr::ungroup()
    limit <- max(abs(df_Categorical$Enrichment), na.rm = TRUE)
    return(ggplot2::ggplot(
      df_Categorical,
      ggplot2::aes(x = 1, y = .data$Category, fill = .data$Enrichment)) +
      ggplot2::geom_tile() +
      ggplot2::geom_text(ggplot2::aes(label = scales::percent(.data$Proportion, accuracy = 1)),
        size = 3) +
      ggplot2::facet_wrap(~Cluster, scales = "free_y") +
      ggplot2::scale_fill_gradient2(low = "#2B6CB0", mid = "white", high = "#C53030",
        midpoint = 0, limits = c(-limit, limit), labels = scales::label_percent()) +
      ggplot2::theme_bw() +
      ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank()) +
      ggplot2::labs(title = "Categorical features enriched within each cluster",

        x = NULL, y = NULL, fill = "Difference from cohort"))
  }
  facet_formula <- if (facet_by == "variable") ~Variable else ~Cluster
  x_var <- if (facet_by == "variable") "Cluster" else "Variable"

  ggplot2::ggplot(
    df_Categorical,
    ggplot2::aes(x = .data[[x_var]], y = .data$Proportion, fill = .data$Value)) +
    ggplot2::geom_col() +
    .SciDataFillScale() +
    ggplot2::facet_wrap(facet_formula) +
    ggplot2::scale_y_continuous(labels = scales::label_percent()) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Categorical composition by cluster",
      x = if (facet_by == "variable") "Cluster" else "Variable",
      y = "Participants", fill = "Category")
}

#' Plot cluster fit-review metrics
#'
#' @description The candidate-model review used to choose the number of
#' clusters: one panel per criterion, one line per model family, with each
#' panel labelled by its preferred direction. A clustering model's own
#' `fit_plot` is this figure, so `Cluster_PlotFitReview(model)` and
#' `model$plots$fit_plot` show the same thing.
#' @param fit_table Candidate-model fit table, or a fitted model from a
#'   `CreateClusterModel_*()` function (its candidate fit table is used).
#' @param x Candidate-count column name. Defaults to `"Classes"`, or to
#'   `"MinPts"` for density-based tables that have no `Classes` column.
#' @param metrics Numeric metric columns to display, in panel order. When
#'   `NULL`, the pipeline's review metrics are used (see Details).
#' @param group Optional candidate-family column, such as `"ModelLabel"` for
#'   Mclust or `"Epsilon"` for HDBSCAN. When `NULL`, it is inferred when
#'   possible.
#' @param title Plot title.
#' @param metric_direction Optional named character vector giving the
#'   preferred direction (`"higher"` or `"lower"`) of metrics, for example
#'   `c(BIC = "lower")`. It overrides the directions recorded by the
#'   clustering pipeline in `attr(fit_table, "MetricDirection")` and the
#'   package defaults.
#' @param ncol Number of panel columns (default 1, one metric per row). Use 2
#'   for slides or other wide, short spaces.
#' @param base_size Base font size passed to \ifelse{latex}{\code{ggplot2::theme_bw()}}{\code{\link[ggplot2:theme_bw]{ggplot2::theme_bw()}}} (default 11).
#' @details
#' SOM mixture reviews show the smallest cluster as a percentage of people,
#' without point labels. Metric directions and marker meanings are described below.
#' Panels form one column with a shared x scale. The ordinary ggplot carries
#' `attr(plot, "recommended_height")` in inches: max(4, 1.5 times the panel
#' count plus 1.5). Use that value for Quarto fig-height or ggsave height;
#' device and viewer sizes are never changed automatically. Ineligible
#' candidates remain faded, small clusters use open markers, and membership
#' means and lowest-cluster means use solid and dashed lines. Recommended
#' remains in the fit table without any ring, highlight or plot label.
#'
#' **Default panels.** SOM + Mclust shows BIC, AIC, ICL and LogLik fitted to
#' nodes, node entropy, person-level boundary percentage, mean and lowest-cluster
#' mean membership probabilities, smallest-cluster participant count, and mean
#' ARI when stability ran. BoundaryPct stays a 0-1 share in the table and is
#' displayed as a percentage. Membership lines are solid/dashed. Other pipelines
#' show their own decision metrics. Pass metrics to choose panels yourself.
#'
#' **Directions.** Each panel is labelled with the metric's preferred
#' direction, such as "BIC (lower is better)". Directions that do not depend on
#' the backend are built in: AIC, BIC and ICL are lower-is-better; LogLik and
#' Entropy are higher-is-better. Reported mixture criteria use
#' AIC = -2 LogLik + 2p, BIC = -2 LogLik + p log(n), and
#' ICL = BIC + 2 times classification entropy, where classification entropy
#' is minus the sum of log maximum posterior probabilities. This reverses
#' mclust's BIC and ICL signs, without changing candidate preferences.
#' For SOM mixtures, n is the number of fitted nodes; occupancy-weighted fits
#' instead use total occupancy, weighted LogLik and weighted classification entropy.
#' AHP directions are recorded in the table; `metric_direction` overrides them.
#'
#' Plots have no subtitles or captions. Membership lines are solid for the
#' mean and dashed for the lowest cluster mean. BIC/AIC/ICL and LogLik use SOM
#' nodes in SOM mixture plots. Open smallest-cluster markers flag a small
#' cluster for review; faded points are ineligible. These displays do not
#' alter the recommendation.
#'
#' **Marked candidates.** The candidate recommended by the composite (AHP)
#' index is retained in the table but is not highlighted in the plot. For SOM + Mclust, point shape shows mixture
#' support: candidates with fewer SOM nodes than mixture parameters
#' ("over-parameterized") or failing the model-support eligibility criteria
#' cannot be recommended. min_cluster_prop only marks small clusters; it does
#' not exclude a candidate or affect the recommendation.
#'
#' **What the criteria describe.** For SOM + Mclust with the default
#' `node_weighting = "uniform"`, AIC, BIC and ICL describe the mixture fitted
#' to the SOM nodes, so the sample size in BIC is the number of nodes in the
#' mixture, not the number of participants. Compare them across candidates on
#' the same map, never across grid sizes.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A `ggplot` object.
#' @export
#' @seealso [Cluster_ModelSelectionTable()],
#'   [Cluster_CompareModels()]
Cluster_PlotFitReview <- function(fit_table, x = "Classes", metrics = NULL,
    group = NULL, title = "Candidate model review", metric_direction = NULL,
    ncol = 1, base_size = 11) {
  if (!is.numeric(ncol) || length(ncol) != 1L || !is.finite(ncol) || ncol < 1) stop("ncol must be a positive integer.")
  if (!is.numeric(base_size) || length(base_size) != 1L || !is.finite(base_size) || base_size <= 0) stop("base_size must be a positive number.")
  fit_table <- .ClusterFitTableFrom(fit_table)
  if (is.null(metrics) && .IsSOMMixtureFitTable(fit_table) &&
      all(c("MeanMembershipProb", "MinClusterMeanMembershipProb") %in% names(fit_table))) {
    return(.SOMCandidateFitPlot(fit_table, ncol = ncol, base_size = base_size))
  }
  # HDBSCAN tables also carry Classes (the number found), but candidates are indexed by MinPts
  if (missing(x) && "MinPts" %in% names(fit_table)) {
    x <- "MinPts"
  }
  if (!x %in% names(fit_table)) {
    stop("x was not found in fit_table: ", x)
  }
  if (is.null(metrics)) {
    metrics <- intersect(.ClusterReviewMetrics(fit_table), names(fit_table))
  }
  metrics <- metrics[metrics %in% names(fit_table)]
  metrics <- metrics[vapply(fit_table[metrics], is.numeric, logical(1))]
  metrics <- metrics[vapply(
    fit_table[metrics], function(x) any(is.finite(x)), logical(1))]
  metrics <- metrics[!grepl("_scaled$", metrics)]
  metrics <- setdiff(metrics, c("StabilitySuccessRate", "Classes", "MinPts", "Epsilon"))
  metrics <- setdiff(metrics, x)
  if (!length(metrics)) stop("No numeric fit metrics are available to plot.")
  if (is.null(group)) {
    group <- if ("ModelLabel" %in% names(fit_table)) {
      "ModelLabel"
    } else if ("Model" %in% names(fit_table)) {
      "Model"
    } else if ("Epsilon" %in% names(fit_table) && x != "Epsilon") {
      "Epsilon"
    } else NULL
  }
  if (!is.null(group) && !group %in% names(fit_table)) {
    stop("group was not found in fit_table: ", group)
  }
  df_Long <- tidyr::pivot_longer(
    as.data.frame(fit_table), dplyr::all_of(metrics),
    names_to = "Metric", values_to = "Value")
  # Panels follow the order of `metrics`, which puts the decision criteria first.
  df_Long$Metric <- factor(df_Long$Metric, levels = metrics)
  df_Long$PlotValue <- df_Long$Value
  is_blrt <- df_Long$Metric == "BLRTPValue"
  df_Long$PlotValue[is_blrt] <- -log10(pmax(df_Long$Value[is_blrt], .Machine$double.xmin))
  is_share <- df_Long$Metric == "BoundaryPct"
  df_Long$PlotValue[is_share] <- 100 * df_Long$Value[is_share]

  has_support_status <- "SupportStatus" %in% names(df_Long)
  if (has_support_status) {
    status <- as.character(df_Long$SupportStatus)
    if ("Eligible" %in% names(df_Long)) {
      status[!(df_Long$Eligible %in% TRUE) & status != "over-parameterized"] <- "ineligible"
    }
    df_Long$SupportStatus <- factor(status, levels = c("supported",
      "under-supported", "over-parameterized",
      if (any(status == "ineligible", na.rm = TRUE)) "ineligible"))
  }

  mapping <- ggplot2::aes(x = .data[[x]], y = .data$PlotValue,
    group = .data$Metric)
  if (!is.null(group)) {
    group_values <- as.character(df_Long[[group]])
    families <- unname(.MclustModelLabels)
    if (identical(group, "ModelLabel") && all(group_values %in% families)) {
      # Colours are assigned over every Mclust family, so a family keeps its
      # colour whether or not the others are in the table.
      df_Long$Group <- factor(group_values, levels = families)
      family_colours <- stats::setNames(.SciDataColorValues(length(families)), families)
      colour_scale <- ggplot2::scale_colour_manual(
        values = family_colours[families %in% group_values])
    } else {
      df_Long$Group <- factor(df_Long[[group]])
      colour_scale <- .SciDataColourScale()
    }
    mapping <- utils::modifyList(mapping, ggplot2::aes(colour = .data$Group,
      group = interaction(.data$Metric, .data$Group)))
  }
  if (has_support_status) {
    mapping <- utils::modifyList(mapping, ggplot2::aes(shape = .data$SupportStatus))
  }

  df_Long$Alpha <- if ("Eligible" %in% names(df_Long)) ifelse(df_Long$Eligible %in% TRUE, 1, .25) else 1
  # HDBSCAN epsilon values often give identical results; without a nudge the
  # lines sit exactly on top of each other and only the last one shows
  position <- if (identical(group, "Epsilon")) ggplot2::position_dodge(width = .3) else "identity"
  plot <- ggplot2::ggplot(df_Long, mapping) +
    ggplot2::geom_point(ggplot2::aes(alpha = .data$Alpha), position = position) +
    ggplot2::scale_alpha_identity()
  if (nrow(fit_table) > 1) plot <- plot + ggplot2::geom_line(position = position)
  if ("BLRTPValue" %in% metrics) {
    plot <- plot + ggplot2::geom_hline(
      data = data.frame(Metric = factor("BLRTPValue", levels = metrics),
        yintercept = -log10(0.05)),
      ggplot2::aes(yintercept = .data$yintercept), inherit.aes = FALSE,
      linetype = "dashed", colour = "grey35")
  }
  if (!is.null(group)) {
    legend_title <- if (identical(group, "ModelLabel")) "Model" else group
    plot <- plot + colour_scale + ggplot2::labs(colour = legend_title)
    # Long family labels ("Model 6: varying variance, varying covariance")
    # overflow a one-row legend above a single-column figure.
    if (max(nchar(levels(df_Long$Group))) > 25) {
      plot <- plot + ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2))
    }
  }
  if (has_support_status) {
    plot <- plot + ggplot2::scale_shape_manual(
      values = c("supported" = 16, "under-supported" = 1,
        "over-parameterized" = 4, "ineligible" = 8),
      name = "SOM mixture support", drop = FALSE)
  }
  plot <- plot +
    ggplot2::facet_wrap(
      ~Metric, scales = "free_y", ncol = ncol,
      labeller = ggplot2::labeller(Metric = function(values)
        .ClusterMetricDirectionLabel(values, fit_table, metric_direction))) +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(legend.position = "top", legend.box = "vertical") +
    ggplot2::labs(
      title = title,
      x = if (identical(x, "Classes")) "Number of clusters" else .ClusterMetricLabel(x),
      y = "Fit metric")
  if (identical(group, "Epsilon")) plot <- plot + ggplot2::labs(
    caption = "Epsilon lines are nudged apart; overlapping values mean epsilon made no difference.")
  attr(plot, "recommended_height") <- max(4, 1.5 * ceiling(length(metrics) / ncol) + 1.5)
  plot
}

# A single-metric raw candidate curve. Used for the elbow, silhouette, BIC,
# and persistence curves each method is judged on.
.ClusterCandidateCurve <- function(fit_table, metric, title, ylab = NULL,
    x = "Classes") {
  if (!metric %in% names(fit_table) ||
      !any(is.finite(fit_table[[metric]]))) return(NULL)
  Cluster_PlotFitReview(fit_table, x = x, metrics = metric, title = title) +
    ggplot2::facet_null() +
    ggplot2::labs(y = if (is.null(ylab)) {
      .ClusterMetricDirectionLabel(metric, fit_table)
    } else ylab)
}

.ClusterStabilityPlots <- function(Stability) {
  if (is.null(Stability) || is.null(Stability$replicates) ||
      !nrow(Stability$replicates)) return(list())
  identifiers <- intersect(
    c("Model", "Classes", "MinPts", "Epsilon"), names(Stability$replicates))
  CandidateLabel <- function(df_Candidate) {
    if (!length(identifiers)) return(rep("Final model", nrow(df_Candidate)))
    apply(df_Candidate[identifiers], 1, function(row) {
      paste(paste0(identifiers, " = ", trimws(row)), collapse = ", ")
    })
  }
  plots <- list()
  if (!is.null(Stability$cluster_recovery) &&
      nrow(Stability$cluster_recovery)) {
    df_Recovery <- Stability$cluster_recovery
    df_Recovery$Candidate <- CandidateLabel(df_Recovery)
    df_Recovery$ClusterDisplay <- .ClusterFactor(df_Recovery$Cluster)
    plots$cluster_recovery <- ggplot2::ggplot(
      df_Recovery,
      ggplot2::aes(x = .data$ClusterDisplay, y = .data$Jaccard)) +
      ggplot2::geom_boxplot() +
      ggplot2::facet_wrap(~Candidate) +
      ggplot2::coord_cartesian(ylim = c(0, 1)) +
      ggplot2::theme_bw() +
      ggplot2::labs(
        title = "Per-cluster subsample recovery",
        x = "Cluster", y = "Jaccard")
  }
  metric_names <- intersect(c("ARI", "VI", "NMI", "FowlkesMallows"),
    names(Stability$replicates))
  if (length(metric_names)) {
    df_Metrics <- Stability$replicates %>%
      dplyr::filter(.data$Status == "success") %>%
      tidyr::pivot_longer(dplyr::all_of(metric_names), names_to = "Metric",
        values_to = "Value")
    if (nrow(df_Metrics)) {
      plots$partition_metrics <- ggplot2::ggplot(
        df_Metrics, ggplot2::aes(x = .data$Value)) +
        ggplot2::geom_histogram(bins = 20, fill = "#3B5BDB") +
        ggplot2::facet_wrap(~.data$Metric, scales = "free") +
        ggplot2::theme_bw() + ggplot2::labs(
          title = "Subsample partition agreement metrics", x = NULL, y = "Refits")
    }
  }
  if (!is.null(Stability$cluster_inclusion) && nrow(Stability$cluster_inclusion)) {
    plots$cluster_inclusion <- ggplot2::ggplot(
      Stability$cluster_inclusion,
      ggplot2::aes(x = factor(.data$Cluster), y = .data$MeanInclusion)) +
      ggplot2::geom_col(fill = "#3B5BDB") +
      ggplot2::geom_errorbar(ggplot2::aes(
        ymin = .data$P05Inclusion, ymax = .data$MeanInclusion), width = .2) +
      ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw() +
      ggplot2::labs(title = "Cluster inclusion across subsample refits",
        x = "Reference cluster", y = "Inclusion probability")
  }
  if (!is.null(Stability$coassignment) &&
      identical(Stability$coassignment$status, "available")) {
    matrix <- Stability$coassignment$matrix
    if (!is.null(matrix)) {
      df_Matrix <- as.data.frame(as.table(matrix), stringsAsFactors = FALSE)
      names(df_Matrix) <- c("Participant1", "Participant2", "Probability")
      plots$coassignment <- ggplot2::ggplot(df_Matrix,
        ggplot2::aes(x = .data$Participant1, y = .data$Participant2,
          fill = .data$Probability)) +
        ggplot2::geom_raster() + ggplot2::scale_fill_viridis_c(limits = c(0, 1)) +
        ggplot2::theme_bw() + ggplot2::theme(
          axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank()) +
        ggplot2::labs(title = "Subsample co-assignment probability", x = "Participant", y = "Participant")
    }
  }
  if (!is.null(Stability$deletion_curve) && nrow(Stability$deletion_curve)) {
    df_Curve <- Stability$deletion_curve
    df_Curve$Candidate <- CandidateLabel(df_Curve)
    plots$deletion_curve <- ggplot2::ggplot(
      df_Curve, ggplot2::aes(x = .data$RetainedFraction,
        y = .data$StabilityARI_Mean, colour = .data$Candidate)) +
      ggplot2::geom_line() + ggplot2::geom_point() +
      # SOM + Mclust summaries report the mean ARI only, so the lower-tail bar is drawn only when present
      (if ("StabilityARI_P05" %in% names(df_Curve)) ggplot2::geom_errorbar(ggplot2::aes(
        ymin = .data$StabilityARI_P05, ymax = .data$StabilityARI_Mean), width = .005)) +
      ggplot2::scale_x_continuous(labels = scales::percent_format()) +
      ggplot2::coord_cartesian(ylim = c(-1, 1)) + ggplot2::theme_bw() +
      ggplot2::labs(title = "Deletion-stability curve", x = "Participants retained",
        y = "All-participant ARI")
  }
  if (!is.null(Stability$co_membership_by_cluster) && nrow(Stability$co_membership_by_cluster)) {
    df_CoMembership <- Stability$co_membership_by_cluster %>%
      tidyr::pivot_longer(c("Cohesion", "CrossMixing"), names_to = "Metric", values_to = "Value")
    df_CoMembership$Candidate <- CandidateLabel(df_CoMembership)
    plots$co_membership <- ggplot2::ggplot(df_CoMembership,
      ggplot2::aes(x = factor(.data$ReferenceCluster), y = .data$Value)) +
      ggplot2::geom_boxplot(fill = "#3B5BDB") +
      ggplot2::facet_grid(Metric ~ Candidate) +
      ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw() +
      ggplot2::labs(title = "Reference-cluster co-membership recovery",
        x = "Reference cluster", y = "Pair probability")
  }
  if (!is.null(Stability$split_merge_reference) && nrow(Stability$split_merge_reference)) {
    df_SplitMerge <- Stability$split_merge_reference
    df_SplitMerge$Candidate <- CandidateLabel(df_SplitMerge)
    plots$split_merge <- ggplot2::ggplot(df_SplitMerge,
      ggplot2::aes(x = factor(.data$ReferenceCluster), y = .data$DominantRefitShare)) +
      ggplot2::geom_boxplot(fill = "#3B5BDB") + ggplot2::facet_wrap(~Candidate) +
      ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw() +
      ggplot2::labs(title = "Reference-cluster split recovery",
        x = "Reference cluster", y = "Dominant refit-cluster share")
  }
  if (!is.null(Stability$profile_recovery) && nrow(Stability$profile_recovery)) {
    df_Profile <- Stability$profile_recovery
    df_Profile$Candidate <- CandidateLabel(df_Profile)
    plots$profile_recovery <- ggplot2::ggplot(df_Profile,
      ggplot2::aes(x = factor(.data$ReferenceCluster), y = .data$ProfileCorrelation)) +
      ggplot2::geom_boxplot(fill = "#3B5BDB") + ggplot2::facet_wrap(~Candidate) +
      ggplot2::coord_cartesian(ylim = c(-1, 1)) + ggplot2::theme_bw() +
      ggplot2::labs(title = "Reference phenotype-profile recovery",
        x = "Reference cluster", y = "Profile correlation")
  }
  plots
}

# Every projection is triaged the same way the SOM pipeline triages it: distance
# beyond the frozen training cutoff, low membership confidence, or both.
.ClusterFitClassPlot <- function(fit_class) {
  df_Class <- dplyr::tibble(FitClass = fit_class)
  df_Class <- dplyr::filter(df_Class, !is.na(.data$FitClass))
  if (!nrow(df_Class)) return(NULL)
  df_Class <- df_Class %>%
    dplyr::count(.data$FitClass, name = "n", .drop = FALSE) %>%
    dplyr::mutate(
      Proportion = .data$n / sum(.data$n),
      Label = paste0(.data$n, " (", sprintf("%.0f%%", 100 * .data$Proportion), ")"))
  ggplot2::ggplot(
    df_Class,
    ggplot2::aes(x = .data$FitClass, y = .data$n, fill = .data$FitClass)) +
    ggplot2::geom_col() +
    ggplot2::geom_text(ggplot2::aes(label = .data$Label), vjust = -0.35) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.12))) +
    ggplot2::scale_fill_manual(values = c(
      "Good fit" = "#2F9E44",
      "Uncertain membership" = "#F59F00",
      "Unusual profile" = "#E9A03B", "Outlier" = "#E8590C",
      "Member of candidate new group" = "#C92A2A",
      "Not mapped (incomplete data)" = "grey65",
      "Poor fit to training structure" = "#E8590C",
      "Potential novel phenotype" = "#C92A2A"), drop = FALSE) +
    ggplot2::guides(fill = "none") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 20, hjust = 1)) +
    ggplot2::labs(
      title = "Projection fit against the frozen training reference",
      x = "Projection fit class", y = "Participants")
}
