#' Plot cluster membership against distance from the map
#'
#' @description Shows the two person-level questions together: how clearly a
#' person belongs to their cluster (x, `MembershipProbability`) and how far
#' they are from the training data (y, `-log10(NoveltyP)`). Dashed lines mark
#' the Unusual and Outlier NoveltyP cut-offs. Corners read as: bottom right =
#' clear member, typical; top right = clear member but far from the map (an
#' extreme version of the cluster); bottom left = between clusters, typical;
#' top left = between clusters and far from the map.
#' @param object A fitted clustering pipeline or a Cluster_Project result whose
#'   `DataWithClusters` has `MembershipProbability` and `NoveltyP`.
#' @param unusual_alpha,outlier_alpha NoveltyP cut-offs drawn as dashed lines
#'   (defaults 0.01 and 0.001, as in the pipelines). With n reference people
#'   NoveltyP cannot fall below 1 / (n + 1); when an alpha is smaller than that,
#'   the line is drawn at the minimum the labels actually use (Outlier then
#'   means farther than every training person), as for `DistanceFit`.
#' @return A ggplot. Points are coloured by Cluster; triangles are boundary
#'   people (`Flag_BoundaryParticipant`), circles are not. Unmapped people are
#'   dropped. Hover text (`aes(text)`) gives ID, cluster and `FitSummary` for
#'   \ifelse{latex}{\code{plotly::ggplotly()}}{\code{\link[plotly:ggplotly]{plotly::ggplotly()}}} with `tooltip = "text"`.
#' @section Interactive visualization:
#' For a single returned ggplot named `p`, use `SciDataReportR::MakeInteractive(p)`
#' to inspect membership, novelty and cluster.
#' Plotly supports zooming and inspection of individual marks.
#' For direct Plotly conversion use `plotly::ggplotly(p, tooltip = "text")`.
#' @export
#' @seealso [Cluster_ExportProbabilities()],
#'   [Cluster_PlotNoveltyCalibration()]
Cluster_PlotMembershipNovelty <- function(object, unusual_alpha = .01, outlier_alpha = .001) {
  people <- object$DataWithClusters
  if (is.null(people) || !all(c("MembershipProbability", "NoveltyP", "Cluster") %in% names(people)))
    stop("object$DataWithClusters needs MembershipProbability, NoveltyP and Cluster.", call. = FALSE)
  id_var <- object$id_var
  id <- if (length(id_var) && id_var %in% names(people)) people[[id_var]] else seq_len(nrow(people))
  boundary <- people[["Flag_BoundaryParticipant"]] %||% rep(FALSE, nrow(people))
  summary <- people[["FitSummary"]] %||% rep(NA_character_, nrow(people))
  df_Plot <- data.frame(
    Membership = people$MembershipProbability,
    Distance = -log10(pmax(people$NoveltyP, 1e-8)),
    NoveltyP = people$NoveltyP,
    Cluster = factor(people$Cluster),
    Boundary = factor(ifelse(boundary %in% TRUE, "Boundary", "Not boundary"),
      levels = c("Not boundary", "Boundary")),
    HoverText = paste0("<b>ID: ", ScidrHoverEscape(id), "</b><br>Cluster: ", ScidrHoverEscape(people$Cluster),
      "<br>Membership probability: ", signif(people$MembershipProbability, 3),
      ScidrHoverField("Novelty p", people$NoveltyP, TRUE),
      ScidrHoverField("Fit", summary)))
  df_Plot <- df_Plot[is.finite(df_Plot$Membership) & is.finite(df_Plot$Distance) & !is.na(df_Plot$Cluster), , drop = FALSE]
  # Draw the cut-offs the labels actually use: with n reference people NoveltyP
  # cannot go below 1 / (n + 1), so a smaller alpha falls back to that minimum
  n_ref <- object$ProjectionFit$policy$distance_fit$n_ref
  training <- is.null(n_ref)
  if (training) n_ref <- NROW(object$ModelInfo_SOM$ProjectionReference$crossfit$distances)
  policy <- if (length(n_ref) && n_ref > 0) .SOMDistancePolicy(n_ref, unusual_alpha, outlier_alpha,
    training = training, inform = FALSE) else NULL
  cut <- if (is.null(policy)) c(unusual_alpha, outlier_alpha) else c(policy$unusual_cutoff, policy$outlier_cutoff)
  label <- c(paste("Unusual, NoveltyP \u2264", signif(cut[1], 2)), paste("Outlier, NoveltyP \u2264", signif(cut[2], 2)))
  if (!is.null(policy) && policy$outlier_rule != "NoveltyP <= outlier_alpha")
    label[2] <- paste0("Outlier: farther than every training person (", outlier_alpha, " not reachable with n = ", n_ref, ")")
  if (!is.null(policy) && policy$unusual_rule != "NoveltyP <= unusual_alpha")
    label[1] <- paste0("Unusual: farther than every training person (", unusual_alpha, " not reachable)")
  df_Lines <- data.frame(y = -log10(cut), label = label)
  ggplot2::ggplot(df_Plot, ggplot2::aes(x = .data$Membership, y = .data$Distance,
      colour = .data$Cluster, shape = .data$Boundary, text = .data$HoverText)) +
    ggplot2::geom_hline(data = df_Lines, ggplot2::aes(yintercept = .data$y),
      linetype = "dashed", colour = "grey40", inherit.aes = FALSE) +
    ggplot2::geom_text(data = df_Lines, ggplot2::aes(x = 0, y = .data$y, label = .data$label),
      hjust = 0, vjust = -.4, size = 3, colour = "grey30", inherit.aes = FALSE) +
    ggplot2::geom_point(size = 2.2, alpha = .85) +
    ggplot2::scale_shape_manual(values = c(`Not boundary` = 16, Boundary = 17), drop = TRUE, name = "Boundary flag") +
    .SciDataColourScale(name = "Cluster") +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::scale_y_continuous(limits = c(0, max(3.3, df_Plot$Distance, na.rm = TRUE))) +
    ggplot2::labs(x = "Membership probability (how clearly in the cluster)",
      y = "-log10(NoveltyP) (how far from the map)") +
    ggplot2::theme_bw()
}
