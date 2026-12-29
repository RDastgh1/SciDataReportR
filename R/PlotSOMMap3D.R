#' View a SOM and its people in three training principal components
#'
#' @description Projects frozen node vectors and mapped people into the first
#' three principal components of the matrix used to train the SOM. Lines connect
#' adjacent grid nodes, making folds and stretches visible. This diagnostic
#' does not refit or reassign the model.
#' @param object A fitted SOM + Mclust, k-means, hierarchical or HDBSCAN pipeline,
#'   or a Cluster_Project result retaining its frozen training map and residuals.
#' @param color_by Colour people by numbered Cluster (default) or NoveltyP,
#'   using [scale_color_pvalue()] for the latter. Nodes always use their saved
#'   cluster colours.
#' @param shape_by DistanceFit or none. Omitted: DistanceFit for projections,
#'   none for fits. Typical uses circle, Unusual diamond, Outlier x. These are
#'   fixed marker symbols, independent of cluster colours or p-value colours.
#' @param show_training For projections, show mapped training people as a
#'   small grey translucent reference cloud (default TRUE). Ignored for fits.
#' @param show_links For projections, add one dark line from each mapped
#'   person to their saved best-matching node (default FALSE). Ignored for fits;
#'   links do not recompute nodes or distances. A link shows only the part of
#'   the person's distance that lies in PC1-PC3, so a short link can still
#'   belong to a person far from the map; hover the person for the full distance.
#' @param max_people Optional maximum number of people to draw (default NULL,
#'   everyone). Larger cohorts are randomly thinned after residuals are aligned;
#'   node sizes still reflect every mapped person.
#' @param seed Seed for the thinning draw, default 23492L. The global random
#'   stream is restored afterwards.
#' @param show_grid Draw the light grey lines joining adjacent grid nodes
#'   (default TRUE). Set FALSE to see links without the grid.
#' @section Interactive visualization:
#' This view already produces an interactive widget. Use the widget directly.
#'
#' @return A titled plotly htmlwidget with grid edges, cluster-coloured nodes
#'   sized by the displayed cohort's occupancy, and smaller translucent people.
#'   Node hover text reports node number, people and cluster; person hover text
#'   reports ID, cluster, MembershipProbability and NoveltyP (NA if unavailable).
#'   PC axes include training explained variance. Unmapped people are excluded
#'   with a message. Legend entries are Grid, Nodes, the grey Training people
#'   reference and Links where applicable, plus separate cluster/shape keys.
#'   The person colour bar describes the
#'   selected variable. Projected people are drawn last. Cluster-colour and
#'   DistanceFit-shape keys are separate legend groups and do not multiply by
#'   cluster. Three independent training components are required.
#' @details Requires the optional plotly package. PCA uses the SOM's frozen
#'   training matrix via PCA_CreateObject(Mode = "omics", backend = "prcomp", rotate = "none",
#'   center = TRUE, scale = FALSE, n_components = 3, Relabel = FALSE).
#'   Nodes and people are placed with PCA_Project(). Projections
#'   use the same training PCA basis; their transformed values are recovered
#'   from retained full-map residuals plus the corresponding node vectors.
#'   Node size describes training occupancy for a fitted model and projected
#'   occupancy for a projection, including mapped people with missing values.
#'   Person coordinates and links require all displayed input coordinates;
#'   partially observed people contribute to occupancy but are omitted from
#'   the 3D person traces. Empty nodes remain visible. If no identifier
#'   was supplied, the input row number is shown.
#'   Parameter-only projections retain the frozen training PCA basis and omit
#'   the training cloud. Masked projections cannot display unmeasured full
#'   coordinates. A shareable fit cannot display its removed training people.
#'
#' @references
#' The interactive map uses `plotly::plot_ly()`.
#'
#' Sievert C (2020). Interactive Web-Based Data Visualization with R,
#' plotly, and shiny. Chapman and Hall/CRC. ISBN 9781138331457.
#' \doi{10.1201/9780429447273}
#'
#' @export
#' @seealso [SOM_PlotMap()],
#'   [SOM_PlotSoftMembership()]
SOM_PlotMap3D <- function(object, color_by = c("Cluster", "NoveltyP"),
    show_training = TRUE, show_links = FALSE, shape_by = c("DistanceFit", "none"),
    show_grid = TRUE, max_people = NULL, seed = 23492L) {
  portable <- !is.null(object$ProjectionParameters)
  if (portable) {
    parameters <- object$ProjectionParameters
    if (is.null(object$DataWithClusters)) stop("Training rows were removed; project a new cohort before plotting people.", call. = FALSE)
    if (length(object$Specification$projection$masked_variables))
      stop("This 3D review needs all training coordinates; masked variables cannot be displayed as measured values.", call. = FALSE)
    if (is.null(parameters$review_basis)) stop("Three independent training components are required.", call. = FALSE)
    object$ModelInfo_SOM <- list(som_codes = parameters$codes, som_grid = parameters$grid)
    if (isTRUE(show_training)) message("Training rows were removed; skipping the training cloud.")
    show_training <- FALSE
  }
  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop("Package 'plotly' is required; install.packages('plotly') to use SOM_PlotMap3D().", call. = FALSE)
  }
  color_by <- match.arg(color_by)
  if (!is.null(max_people) && (!is.numeric(max_people) || length(max_people) != 1L ||
      !is.finite(max_people) || max_people < 1 || max_people != floor(max_people)))
    stop("max_people must be NULL or a positive integer.", call. = FALSE)
  for (value in list(show_training, show_links, show_grid)) if (!is.logical(value) || length(value) != 1L || is.na(value))
    stop("show_training, show_links and show_grid must be TRUE or FALSE.", call. = FALSE)
  projected <- inherits(object, "Project_SOMClust") || portable
  shape_by <- if (missing(shape_by) && !projected) "none" else match.arg(shape_by)
  if (is.null(object$ModelInfo_SOM) ||
      (!projected && !any(grepl("^Pipeline_SOM_", class(object))))) {
    stop("object must be a fitted SOM pipeline or its projection result.", call. = FALSE)
  }
  df_People <- object$DataWithClusters
  codes <- as.matrix(object$ModelInfo_SOM$som_codes)
  zmat <- if (!portable) .SOMTrainingMatrix(object) else NULL
  mapped <- !is.na(df_People$SOM_Node)
  if (!portable && (is.null(zmat) || ncol(zmat) < 3L)) stop("Three independent training components are required.", call. = FALSE)
  if (portable) {
    person_matrix <- .ClusterObservedMatrix(parameters, df_People, parameters$variables)
  } else if (projected) {
    df_Residuals <- object$ProjectionFit$residuals
    columns <- paste0("Resid_", object$vars_used)
    if (!all(columns %in% names(df_Residuals)) || nrow(df_Residuals) != nrow(df_People)) {
      stop("Row-aligned full-map projection residuals are required.", call. = FALSE)
    }
    person_matrix <- as.matrix(df_Residuals[, columns, drop = FALSE])
    person_matrix[mapped, ] <- person_matrix[mapped, , drop = FALSE] +
      codes[df_People$SOM_Node[mapped], , drop = FALSE]
  } else {
    if (nrow(zmat) == nrow(df_People)) person_matrix <- zmat else {
      if (nrow(zmat) != sum(mapped)) stop("Training matrix is not aligned with training people.", call. = FALSE)
      person_matrix <- matrix(NA_real_, nrow(df_People), ncol(zmat))
      person_matrix[mapped, ] <- zmat
    }
  }
  node_n <- tabulate(df_People$SOM_Node[mapped], nrow(codes))
  mapped <- mapped & rowSums(!is.finite(person_matrix)) == 0L
  if (sum(!mapped)) message(sum(!mapped), " unmapped people excluded.")
  # Node size keeps the full cohort's occupancy even when people are thinned
  if (!is.null(max_people) && sum(mapped) > max_people) {
    # Thin people only after residuals are row-aligned, so the two cannot drift
    # apart; the caller's random stream is left untouched.
    shown <- .WithClusterSeed(seed, sort(sample(which(mapped), max_people)))
    message("Showing a random ", max_people, " of ", sum(mapped), " mapped people.")
    mapped[setdiff(which(mapped), shown)] <- FALSE
  }
  if (portable) {
    basis <- parameters$review_basis
    eigenvalues <- basis$eigenvalues
    if (length(eigenvalues) < 3L || eigenvalues[3] <= .Machine$double.eps * eigenvalues[1])
      stop("Three independent training components are required.", call. = FALSE)
    Project <- function(values) {
      df_Values <- as.data.frame(values)
      names(df_Values) <- basis$variables
      as.matrix(PCA_Project(df_Values, PCAInput = basis$PCAObject, center = TRUE, scale = FALSE)$Scores)[, basis$order, drop = FALSE]
    }
  } else {
  zmat <- zmat[rowSums(!is.finite(zmat)) == 0L, , drop = FALSE]
  if (nrow(zmat) < 4L) stop("Three independent training components are required.", call. = FALSE)
  df_Training <- as.data.frame(zmat)
  # Stable variable names are shared by the frozen nodes and projected people.
  names(df_Training) <- paste0("SOMVariable", seq_len(ncol(zmat)))
  pca <- PCA_CreateObject(df_Training, names(df_Training), Mode = "omics", backend = "prcomp",
    rotate = "none", center = TRUE, scale = FALSE, n_components = 3L, Relabel = FALSE)
  eigenvalues <- pca$pcaresults$values
  if (length(eigenvalues) < 3L || eigenvalues[3] <= .Machine$double.eps * eigenvalues[1])
    stop("Three independent training components are required.", call. = FALSE)
  # PCA_CreateObject orders loading displays by their largest loading. Restore
  # descending score variance for PC1-PC3, without recomputing the PCA basis.
  pc_order <- order(vapply(pca$Scores, stats::var, numeric(1)), decreasing = TRUE)
  Project <- function(values) {
    df_Values <- as.data.frame(values)
    names(df_Values) <- names(df_Training)
    as.matrix(PCA_Project(df_Values, PCAInput = pca, center = TRUE, scale = FALSE)$Scores)[, pc_order, drop = FALSE]
  }
  }
  person_pc <- Project(person_matrix[mapped, , drop = FALSE])
  node_pc <- Project(codes)
  df_Nodes <- if (portable) parameters$nodes else if (projected) object$ProjectionFit$node else object$ModelFit$node
  node_cluster <- df_Nodes$Cluster[match(seq_len(nrow(codes)), df_Nodes$NodeID)]
  clusters <- sort(unique(c(node_cluster, df_People$Cluster[mapped])))
  colors <- stats::setNames(.SciDataColorValues(length(clusters)), as.character(clusters))
  node_color <- unname(colors[as.character(node_cluster)])
  node_color[is.na(node_color)] <- "grey60"
  id_var <- object$id_var
  if (is.null(id_var) && projected) {
    id_columns <- setdiff(names(object$ProjectionFit$residuals), c(paste0("Resid_", object$vars_used), ".row_id"))
    if (length(id_columns)) id_var <- id_columns[[1L]]
  }
  id <- if (length(id_var) && id_var %in% names(df_People)) df_People[[id_var]] else
    if (".row_id" %in% names(df_People)) df_People$.row_id else seq_len(nrow(df_People))
  membership <- df_People$MembershipProbability
  if (is.null(membership)) membership <- rep(NA_real_, nrow(df_People))
  novelty <- df_People$NoveltyP
  if (is.null(novelty)) novelty <- rep(NA_real_, nrow(df_People))
  person_hover <- paste0("ID: ", htmltools::htmlEscape(as.character(id[mapped])),
    "<br>Cluster: ", df_People$Cluster[mapped],
    "<br>MembershipProbability: ", signif(membership[mapped], 4),
    "<br>NoveltyP: ", signif(novelty[mapped], 4),
    if (!is.null(df_People$DistanceFit)) paste0("<br>DistanceFit: ", df_People$DistanceFit[mapped]) else "",
    "<br>Node: ", df_People$SOM_Node[mapped],
    # Full distance uses every variable; the 3D link shows only its PC1-PC3 part
    "<br>Distance to node (all variables): ",
    signif(sqrt(rowSums((person_matrix[mapped, , drop = FALSE] -
      codes[df_People$SOM_Node[mapped], , drop = FALSE])^2)), 3),
    "<br>Distance shown in 3D: ",
    signif(sqrt(rowSums((person_pc - node_pc[df_People$SOM_Node[mapped], , drop = FALSE])^2)), 3))
  if (!any(mapped)) person_hover <- character()
  pairs <- which(.SOMGridAdjacency(object$ModelInfo_SOM$som_grid$pts) &
    upper.tri(matrix(FALSE, nrow(codes), nrow(codes))), arr.ind = TRUE)
  edge <- lapply(1:3, function(axis) as.vector(rbind(node_pc[pairs[, 1], axis],
    node_pc[pairs[, 2], axis], NA_real_)))
  plot <- plotly::plot_ly()
  # Grid kept light so person-to-node links stand out against it
  if (show_grid) plot <- plot %>% plotly::add_trace(x = edge[[1]], y = edge[[2]], z = edge[[3]], type = "scatter3d",
      mode = "lines", line = list(color = "grey82", width = 1), name = "Grid", legendrank = 1, hoverinfo = "skip")
  plot <- plot %>%
    plotly::add_trace(x = node_pc[, 1], y = node_pc[, 2], z = node_pc[, 3], type = "scatter3d",
      mode = "markers", marker = list(color = node_color, size = 6 + 3 * sqrt(node_n),
        line = list(color = "grey25", width = .5)), name = "Nodes", legendrank = 2,
      text = paste0("Node: ", seq_len(nrow(codes)), "<br>People: ", node_n,
        "<br>Cluster: ", node_cluster), hoverinfo = "text")
  if (projected && show_training) {
    training_pc <- Project(zmat)
    plot <- plot %>% plotly::add_trace(x = training_pc[, 1], y = training_pc[, 2], z = training_pc[, 3],
      type = "scatter3d", mode = "markers", name = "Training people", legendrank = 3,
      marker = list(color = "grey65", size = 1, opacity = .12), hoverinfo = "skip")
  }
  if (projected && show_links) {
    links <- if (nrow(person_pc)) lapply(1:3, function(axis) as.vector(rbind(person_pc[, axis],
      node_pc[df_People$SOM_Node[mapped], axis], NA_real_))) else rep(list(numeric()), 3L)
    plot <- plot %>% plotly::add_trace(x = links[[1]], y = links[[2]], z = links[[3]],
      type = "scatter3d", mode = "lines", name = "Links", legendrank = 5,
      line = list(color = "grey10", width = 2.5), opacity = .7, hoverinfo = "skip")
  }
  # Projected people are opaque so DistanceFit shapes are visible
  # Nodes are the map, so they stay larger than any person
  marker <- if (projected) list(size = 3, opacity = .85) else list(size = 2, opacity = .3)
  if (color_by == "NoveltyP") {
    scale <- scale_color_pvalue()
    values <- pmin(pmax(novelty[mapped], 1e-8), 1)
    limits <- range(scale$transform(c(1e-8, 1)))
    positions <- seq(0, 1, length.out = 256L)
    palette <- scale$palette(positions)
    breaks <- c(1, .1, .05, .01, .001)
    marker <- c(marker, list(color = scales::rescale(scale$transform(values), from = limits), cmin = 0, cmax = 1,
      colorscale = lapply(seq_along(positions), function(i) list(positions[[i]], palette[[i]])),
      showscale = TRUE, colorbar = list(title = "NoveltyP", len = .5,
        tickvals = scales::rescale(scale$transform(breaks), from = limits), ticktext = c("1", "0.1", "0.05", "0.01 Unusual", "0.001 Outlier"))))
  } else marker$color <- unname(colors[as.character(df_People$Cluster[mapped])])
  symbols <- c(Typical = "circle", Unusual = "diamond", Outlier = "x")
  if (shape_by == "DistanceFit") {
    if (is.null(df_People$DistanceFit) || any(!as.character(df_People$DistanceFit[mapped]) %in% names(symbols)))
      stop("DistanceFit is unavailable for mapped people; use shape_by = 'none'.", call. = FALSE)
    marker$symbol <- unname(symbols[as.character(df_People$DistanceFit[mapped])])
  } else marker$symbol <- rep("circle", sum(mapped))
  # Infinity serializes to JSON null: these keys have no plotted coordinates.
  for (cluster in names(colors)) plot <- plot %>% plotly::add_trace(x = Inf, y = Inf, z = Inf,
    type = "scatter3d", mode = "markers", name = paste("Cluster", cluster), showlegend = TRUE, legendgroup = "clusters",
    legendgrouptitle = list(text = "Cluster colours"), legendrank = 6,
    marker = list(size = 4, color = unname(colors[cluster]), symbol = "circle"), hoverinfo = "skip")
  # One trace per DistanceFit level, so clicking a shape key in the legend shows
  # or hides those people (double-click isolates them, e.g. only Outliers)
  fit_level <- if (shape_by == "DistanceFit") as.character(df_People$DistanceFit[mapped]) else rep("All", sum(mapped))
  levels_shown <- if (shape_by == "DistanceFit") names(symbols) else "All"
  for (level in levels_shown) {
    keep <- fit_level == level
    marker_level <- marker
    for (field in c("color", "symbol")) if (length(marker[[field]]) == sum(mapped))
      marker_level[[field]] <- marker[[field]][keep]
    if (color_by == "NoveltyP" && level != levels_shown[[1]]) marker_level$showscale <- FALSE
    if (!any(keep)) marker_level$symbol <- unname(symbols[level])
    group_name <- if (projected) "Projected people" else "Training people"
    plot <- plot %>% plotly::add_trace(
      x = if (any(keep)) person_pc[keep, 1] else Inf, y = if (any(keep)) person_pc[keep, 2] else Inf,
      z = if (any(keep)) person_pc[keep, 3] else Inf,
      type = "scatter3d", mode = "markers",
      name = if (level == "All") group_name else paste0(level, " (n = ", sum(keep), ")"),
      showlegend = TRUE, legendgroup = paste0("fit-", level),
      legendgrouptitle = if (level == levels_shown[[1]] && level != "All")
        list(text = paste(group_name, "by distance fit")) else NULL,
      legendrank = 7, marker = marker_level,
      text = if (any(keep)) person_hover[keep] else "", hoverinfo = "text")
  }
  variance <- 100 * eigenvalues[1:3] / sum(eigenvalues)
  axes <- lapply(1:3, function(i) list(title = sprintf("PC%d (%.1f%%)", i, variance[i])))
  plotly::layout(plot, title = if (projected) "SOM map with projected people" else "SOM map with training people",
    scene = list(xaxis = axes[[1]], yaxis = axes[[2]], zaxis = axes[[3]]))
}
