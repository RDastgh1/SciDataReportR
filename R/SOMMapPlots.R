# SOM grid geometry ------------------------------------------------------------

# kohonen places hexagonal and rectangular grids on unit spacing, so two nodes
# are neighbours when their grid centres are one unit apart.
.SOMGridAdjacency <- function(pts) {
  adjacent <- as.matrix(stats::dist(pts)) <= 1.01
  diag(adjacent) <- FALSE
  adjacent
}

# A node is on a cluster border when any neighbour belongs to another cluster.
.SOMBorderNodes <- function(clusters, adjacent) {
  vapply(seq_along(clusters), function(i) {
    neighbours <- clusters[adjacent[i, ]]
    any(!is.na(clusters[i]) & !is.na(neighbours) & neighbours != clusters[i])
  }, logical(1))
}

# Polygon vertices for every node: pointy-top hexagons (kohonen offsets
# alternate rows by half a node) or unit squares.
.SOMNodeShapes <- function(pts, topo = "hexagonal") {
  if (identical(topo, "hexagonal")) {
    angles <- pi / 6 + (0:5) * pi / 3
    radius <- 1 / sqrt(3)
  } else {
    angles <- pi / 4 + (0:3) * pi / 2
    radius <- sqrt(2) / 2
  }
  data.frame(
    NodeID = rep(seq_len(nrow(pts)), each = length(angles)),
    x = rep(pts[, 1], each = length(angles)) + radius * cos(angles),
    y = rep(pts[, 2], each = length(angles)) + radius * sin(angles))
}

# The shared edge between each pair of neighbouring nodes in different
# clusters: perpendicular to the line joining their centres, through its
# midpoint, one hexagon side (or one square side) long.
.SOMBorderSegments <- function(pts, clusters, adjacent, topo = "hexagonal") {
  pairs <- which(adjacent & upper.tri(adjacent), arr.ind = TRUE)
  differs <- !is.na(clusters[pairs[, 1]]) & !is.na(clusters[pairs[, 2]]) &
    clusters[pairs[, 1]] != clusters[pairs[, 2]]
  pairs <- pairs[differs, , drop = FALSE]
  if (!nrow(pairs)) {
    return(data.frame(x = numeric(), y = numeric(), xend = numeric(), yend = numeric()))
  }
  from <- pts[pairs[, 1], , drop = FALSE]
  to <- pts[pairs[, 2], , drop = FALSE]
  middle <- (from + to) / 2
  direction <- (to - from) / sqrt(rowSums((to - from)^2))
  half <- if (identical(topo, "hexagonal")) 1 / (2 * sqrt(3)) else 0.5
  data.frame(
    x = middle[, 1] - direction[, 2] * half, y = middle[, 2] + direction[, 1] * half,
    xend = middle[, 1] + direction[, 2] * half, yend = middle[, 2] - direction[, 1] * half)
}

.SOMMapModelParts <- function(object, caller) {
  if (!is.null(object$ProjectionParameters)) {
    parameters <- object$ProjectionParameters
    if (!isTRUE(parameters$som)) stop(caller, "() needs a SOM model.", call. = FALSE)
    return(list(pts = as.matrix(parameters$grid$pts), topo = parameters$grid$topo,
      node_df = parameters$nodes, clusters = parameters$nodes$Cluster,
      node_n = parameters$nodes$NodeN, codes = parameters$codes))
  }
  if (!is.list(object) || is.data.frame(object)) {
    stop(caller, "() needs a model from CreateClusterModel_SOM_MClust().", call. = FALSE)
  }
  som_grid <- object$ModelInfo_SOM$som_grid
  node_df <- if (inherits(object, "Project_SOMClust")) object$ProjectionFit$node else object$ModelFit$node
  if (is.null(som_grid$pts) || !is.data.frame(node_df) ||
      !all(c("NodeID", "Cluster") %in% names(node_df))) {
    stop(caller, "() needs a model from CreateClusterModel_SOM_MClust().", call. = FALSE)
  }
  pts <- as.matrix(som_grid$pts)
  nodes <- seq_len(nrow(pts))
  node_df <- node_df[match(nodes, node_df$NodeID), , drop = FALSE]
  node_n <- if ("NodeN" %in% names(node_df)) node_df$NodeN else
    tabulate((if (inherits(object, "Project_SOMClust")) object$DataWithClusters else object$DataWithClusters)$SOM_Node, length(nodes))
  list(pts = pts, topo = if (is.null(som_grid$topo)) "hexagonal" else som_grid$topo,
    node_df = node_df, clusters = node_df$Cluster, node_n = node_n,
    codes = as.matrix(object$ModelInfo_SOM$som_codes))
}

# Resolve raw and Z_ names using the same model order as the node fill.
.SOMMapVariables <- function(variables, codes, object, argument) {
  columns <- match(variables, colnames(codes))
  missing <- is.na(columns)
  columns[missing] <- match(paste0("Z_", variables[missing]), colnames(codes))
  if (length(object$vars_used) == ncol(codes)) {
    missing <- is.na(columns)
    columns[missing] <- match(sub("^Z_", "", variables[missing]),
      sub("^Z_", "", object$vars_used))
  }
  if (anyNA(columns)) stop(argument, " contains unknown clustering variable(s): ",
    paste(variables[is.na(columns)], collapse = ", "), ". Available variables: ",
    paste(colnames(codes), collapse = ", "), ".", call. = FALSE)
  columns
}

.SOMMapRadar <- function(parts, columns, variables) {
  codes <- parts$codes[, columns, drop = FALSE]
  radii <- apply(codes, 2, function(values) {
    limits <- range(values, na.rm = TRUE)
    if (diff(limits) == 0) return(rep(0.55, length(values)))
    0.1 + 0.9 * (values - limits[1]) / diff(limits)
  })
  radii <- matrix(radii, nrow = nrow(codes))
  n_variables <- length(columns)
  # Sample circular arcs; each sector closes through its node's centre.
  n_segments <- max(8L, ceiling(96 / n_variables))
  df_Radar <- dplyr::bind_rows(lapply(seq_len(nrow(codes)), function(node) {
    dplyr::bind_rows(lapply(seq_along(columns), function(variable) {
      middle <- 2 * pi * (variable - 1) / n_variables
      angles <- seq(middle - pi / n_variables, middle + pi / n_variables,
        length.out = n_segments + 1L)
      radius <- 0.45 * radii[node, variable]
      data.frame(NodeID = node, Variable = variables[variable],
        GlyphID = (node - 1L) * n_variables + variable,
        x = parts$pts[node, 1] + c(0, radius * sin(angles), 0),
        y = parts$pts[node, 2] + c(0, radius * cos(angles), 0))
    }))
  }))
  df_Radar$Variable <- factor(df_Radar$Variable, levels = variables)
  df_Radar
}

.SOMMapPointData <- function(object, data, n_nodes, seed) {
  df_Points <- data %||% object$DataWithClusters
  if (!is.data.frame(df_Points)) stop("data must be a data frame containing SOM_Node or the model's id_var.", call. = FALSE)
  if (!"SOM_Node" %in% names(df_Points)) {
    id_var <- object$id_var
    df_Training <- object$DataWithClusters
    if (length(id_var) != 1L || !id_var %in% names(df_Points) ||
        !all(c(id_var, "SOM_Node") %in% names(df_Training))) {
      stop("data must contain SOM_Node or the model's id_var.", call. = FALSE)
    }
    keys <- df_Training[[id_var]]
    if (anyDuplicated(keys[!is.na(keys)])) stop("The model's id_var has duplicated keys; cannot join SOM nodes safely.", call. = FALSE)
    matched <- match(df_Points[[id_var]], keys)
    matched[is.na(df_Points[[id_var]])] <- NA_integer_
    vars_Added <- setdiff(names(df_Training), names(df_Points))
    for (variable in vars_Added) {
      df_Points[[variable]] <- df_Training[[variable]][matched]
      attr(df_Points[[variable]], "label") <- attr(df_Training[[variable]], "label", exact = TRUE)
    }
    message("Joined SOM rows by ", id_var, ": ", sum(is.na(matched)),
      " unmatched; ", sum(is.na(df_Points[[id_var]])), " missing IDs; ",
      sum(duplicated(df_Points[[id_var]]) & !is.na(df_Points[[id_var]])),
      " duplicated input keys; 0 records added; ", length(vars_Added), " variables added.")
  }
  missing <- is.na(df_Points$SOM_Node)
  if (any(missing)) message("Dropped ", sum(missing), " rows with missing SOM_Node.")
  df_Points <- dplyr::filter(df_Points, !is.na(.data$SOM_Node))
  nodes <- df_Points$SOM_Node
  if (!is.numeric(nodes) || any(!is.finite(nodes) | nodes != floor(nodes) |
      nodes < 1 | nodes > n_nodes)) stop("SOM_Node must contain valid node IDs.", call. = FALSE)
  jitter <- .WithClusterSeed(seed, {
    angle <- stats::runif(length(nodes), 0, 2 * pi)
    radius <- 0.3 * sqrt(stats::runif(length(nodes)))
    cbind(radius * cos(angle), radius * sin(angle))
  })
  df_Points$.SOMJitterX <- jitter[, 1]
  df_Points$.SOMJitterY <- jitter[, 2]
  df_Points
}

# Build after the fitted/projected object is complete. Plot failures must never
# prevent a fit or projection from returning.
.SOMMapStaticPlots <- function(object) {
  Build <- function(...) tryCatch(PlotSOMMap(object, fill = "None", ...),
    error = function(error) {
      warning("Could not build static SOM plot: ", conditionMessage(error), call. = FALSE)
      NULL
    })
  list(Circular_static = Build(glyph = "Radar", borders = TRUE),
    Cloud_static = Build(points = TRUE, point_colour = "Cluster", borders = TRUE))
}

#' Plot the SOM of a SOM + Mclust model
#'
#' @description Draws the trained self-organizing map as its grid of nodes,
#' coloured by cluster, by the number of participants on each node, by the
#' share of boundary participants, by the U-matrix, or by one clustering
#' variable. Black lines mark cluster borders: the edges between neighbouring
#' nodes that belong to different clusters.
#' @param object A model from [CreateClusterModel_SOM_MClust()] or a
#'   [ProjectCluster()] result using its frozen training map.
#' @param fill What to colour nodes by: `"Cluster"` (each node's Mclust
#'   cluster), `"People"` (training participants whose best-matching node it
#'   is), `"Boundary"` (the share of those participants flagged as boundary
#'   participants under soft assignment), `"UMatrix"` (the mean distance from
#'   the node's prototype to its neighbours' prototypes), or the name of a
#'   clustering variable (the node prototypes' values for that variable, on the
#'   scale the SOM was trained on). `"None"` draws light-grey nodes with
#'   white outlines and no background-fill legend.
#' @param borders Logical; draw cluster borders.
#' @param highlight_nodes Optional node IDs to outline, for example
#'   `ExplainSOMAssignment(model, row)$nodes$NodeID`.
#' @param title Plot title. `NULL` names the point layer, radar layer, or `fill`,
#'   in that priority order.
#' @param glyph Optional node glyph: `"None"` (default) or `"Radar"`, a circular
#'   glyph with one variable-coloured wedge per clustering variable.
#' @param glyph_variables Clustering variables to show as wedges, using raw or
#'   `Z_` names. `NULL` uses all variables in model order.
#' @param glyph_colour Wedge outline colour; default `"white"`. Use `"Cluster"`
#'   (or the model's cluster-column name) for node phenotype colours from
#'   SciDataPalette, or a literal colour such as `"black"`. Wedge fills always
#'   identify variables.
#' @param glyph_alpha Wedge fill and outline opacity, between 0 and 1; default 0.8.
#' @param glyph_linewidth Wedge outline width; default 0.3.
#' @param points Logical; draw individuals inside their best-matching nodes.
#' @param data Optional point data containing `SOM_Node`, or the model's `id_var`
#'   to join to `object$DataWithClusters`. Defaults to `object$DataWithClusters`.
#'   Missing node assignments are dropped with a count message. Joins preserve
#'   input rows and report unmatched/missing IDs, duplicate input keys, and added
#'   columns; duplicate model IDs cause an error.
#' @param point_colour A column name (checked first) or literal colour. Cluster
#'   columns always use the discrete cluster palette, including numeric IDs. Character,
#'   factor and logical columns use SciDataPalette; numeric columns use viridis.
#' @param point_alpha Constant opacity (default 0.6), or a numeric column name
#'   mapped through an alpha scale with range `c(0.1, 1)`.
#' @param point_size Point size; default 0.3.
#' @param seed Local jitter seed; default 23492L. The global RNG state is preserved.
#' @details Radar radii rescale each variable's codebook values across nodes by
#'   min-max scaling to `[0.1, 1]`; constant variables use the midpoint 0.55.
#'   Glyphs fit inside each node. Equal-angle wedges follow `glyph_variables`
#'   (or the model's variable order), clockwise with the first wedge centred at
#'   12 o'clock. Wedge colours come from SciDataPalette in model variable order,
#'   so subsetting or reordering variables preserves their colours. The Variable
#'   legend uses stored model labels, falling back to column labels and then raw
#'   names. Background node fills have a separate legend, including a discrete
#'   Cluster legend for numeric cluster IDs. Points
#'   are jittered uniformly within a disc of radius 0.3 node spacings. Layers
#'   are drawn as nodes, borders, radars, points, then highlighted nodes.
#' @details Node IDs follow kohonen's numbering, row by row from the bottom
#'   left of the map; they match `ModelFit$node$NodeID` and the participant
#'   column `SOM_Node`. Nodes with no training participants are grey in the
#'   boundary map. High U-matrix values mark places where neighbouring
#'   prototypes differ most; when they line up with cluster borders, the
#'   clusters follow natural gaps in the data rather than cutting a continuum
#'   (see `ModelInfo_SOM$diagnostics$border_alignment`).
#' @return A `ggplot` object.
#' @examples
#' \donttest{
#' data(SimulatedPhenotypeData)
#' df_Training <- dplyr::filter(SimulatedPhenotypeData, .data$Cohort == "Training")
#' model <- CreateClusterModel_SOM_MClust(
#'   df_Training, paste0("Var", 1:4), method = "finalize",
#'   final_model = 1, final_k = 3, som_xdim = 6, som_ydim = 6
#' )
#' PlotSOMMap(model)
#' PlotSOMMap(model, fill = "Boundary")
#' PlotSOMMap(model, fill = "Var1")
#' PlotSOMMap(model, fill = "None", glyph = "Radar")
#' PlotSOMMap(model, fill = "Cluster", glyph = "Radar")
#' PlotSOMMap(model, fill = "None", points = TRUE, point_colour = "Cluster")
#' }
#' @details Grey boundary-map nodes have no mapped training people. Cluster 0
#'   is density-method noise. The map is a grid display, not a distance-preserving
#'   projection of people. There are no
#'   subtitles or captions.
#' @export
PlotSOMMap <- function(object, fill = "Cluster", borders = TRUE,
    highlight_nodes = NULL, title = NULL, glyph = c("None", "Radar"),
    glyph_variables = NULL, glyph_colour = "white", glyph_alpha = 0.8,
    glyph_linewidth = 0.3, points = FALSE, data = NULL,
    point_colour = "Cluster", point_alpha = 0.6, point_size = 0.3,
    seed = 23492L) {
  parts <- .SOMMapModelParts(object, "PlotSOMMap")
  if (!is.character(fill) || length(fill) != 1L || is.na(fill)) {
    stop("fill must be a single string.", call. = FALSE)
  }
  glyph <- match.arg(glyph)
  CheckNumber <- function(value, name, upper = Inf) {
    if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
        !is.finite(value) || value < 0 || value > upper) {
      stop(name, " must be a single number between 0 and ", upper, ".", call. = FALSE)
    }
  }
  CheckColour <- function(value, name) {
    if (!is.character(value) || length(value) != 1L || is.na(value))
      stop(name, " must be a single string.", call. = FALSE)
    tryCatch(grDevices::col2rgb(value), error = function(error)
      stop(name, " must name a column or a valid colour.", call. = FALSE))
  }
  n_nodes <- nrow(parts$pts)
  codes <- parts$codes
  variable_column <- NA_integer_
  if (!fill %in% c("Cluster", "People", "Boundary", "UMatrix", "None")) {
    variable_column <- .SOMMapVariables(fill, codes, object, "fill")
  }

  adjacent <- .SOMGridAdjacency(parts$pts)
  df_Shapes <- .SOMNodeShapes(parts$pts, parts$topo)
  if (fill == "None") {
    values <- rep("grey90", n_nodes)
    fill_scale <- ggplot2::scale_fill_identity(guide = "none")
    default_title <- "SOM nodes"
  } else if (fill == "Cluster") {
    values <- .ClusterFactor(parts$clusters)
    fill_scale <- ggplot2::scale_fill_manual(
      values = .SciDataNamedValues(levels(values), fixed = c(Noise = "grey70")),
      name = "Cluster", drop = FALSE)
    default_title <- "SOM nodes by cluster"
  } else if (fill == "People") {
    values <- parts$node_n
    fill_scale <- ggplot2::scale_fill_viridis_c(name = "Participants")
    default_title <- "Participants per SOM node"
  } else if (fill == "Boundary") {
    if (is.null(object$DataWithClusters)) stop("Training rows were removed; project a new cohort to show its boundary proportions.", call. = FALSE)
    individual <- if (inherits(object, "Project_SOMClust")) object$DataWithClusters else object$DataWithClusters
    flagged <- !is.na(individual$SOM_Node) & !is.na(individual$Flag_BoundaryParticipant)
    values <- rep(NA_real_, n_nodes)
    shares <- tapply(as.numeric(individual$Flag_BoundaryParticipant[flagged]),
      individual$SOM_Node[flagged], mean)
    values[as.integer(names(shares))] <- as.numeric(shares)
    fill_scale <- ggplot2::scale_fill_viridis_c(name = "Boundary\nparticipants",
      limits = c(0, 1), labels = scales::label_percent(), na.value = "grey85")
    default_title <- "Boundary participants per SOM node"
  } else if (fill == "UMatrix") {
    u_matrix <- object$ModelInfo_SOM$diagnostics$u_matrix
    values <- if (is.data.frame(u_matrix) && nrow(u_matrix) == n_nodes) {
      u_matrix$U[match(seq_len(n_nodes), u_matrix$NodeID)]
    } else {
      rowSums(as.matrix(stats::dist(codes)) * adjacent) / rowSums(adjacent)
    }
    fill_scale <- ggplot2::scale_fill_viridis_c(name = "Distance to\nneighbours")
    default_title <- "U-matrix: distance between neighbouring node prototypes"
  } else {
    values <- codes[, variable_column]
    limit <- max(abs(values), na.rm = TRUE)
    fill_scale <- ggplot2::scale_fill_gradient2(
      low = "#1864AB", mid = "white", high = "#C92A2A", midpoint = 0,
      limits = c(-limit, limit), name = "Node\nprototype")
    variable <- if (variable_column <= length(object$vars_used)) {
      object$vars_used[[variable_column]]
    } else fill
    default_title <- .ClusterVariableLabel(object$DataWithClusters, variable)
  }
  df_Shapes$Value <- values[df_Shapes$NodeID]

  plot <- ggplot2::ggplot(df_Shapes, ggplot2::aes(
      x = .data$x, y = .data$y, group = .data$NodeID, fill = .data$Value)) +
    ggplot2::geom_polygon(colour = "white", linewidth = 0.3) +
    fill_scale
  if (isTRUE(borders)) {
    df_Borders <- .SOMBorderSegments(parts$pts, parts$clusters, adjacent, parts$topo)
    if (nrow(df_Borders)) {
      plot <- plot + ggplot2::geom_segment(data = df_Borders,
        ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
        inherit.aes = FALSE, colour = "black", linewidth = 0.8, lineend = "round")
    }
  }
  if (glyph == "Radar") {
    CheckNumber(glyph_alpha, "glyph_alpha", 1)
    CheckNumber(glyph_linewidth, "glyph_linewidth")
    if (!is.null(glyph_variables) && (!is.character(glyph_variables) ||
        !length(glyph_variables) || anyNA(glyph_variables))) {
      stop("glyph_variables must be a non-empty character vector.", call. = FALSE)
    }
    columns <- if (is.null(glyph_variables)) seq_len(ncol(codes)) else
      .SOMMapVariables(glyph_variables, codes, object, "glyph_variables")
    columns <- unique(columns)
    vars_Model <- if (length(object$vars_used) == ncol(codes)) object$vars_used else
      sub("^Z_", "", colnames(codes))
    vars_Glyph <- vars_Model[columns]
    df_Radar <- .SOMMapRadar(parts, columns, vars_Glyph)
    variable_labels <- vapply(vars_Glyph, function(variable) {
      labels <- object$Specification$variable_labels
      label <- if (variable %in% names(labels)) labels[[variable]] else NULL
      if (is.null(label) || !length(label) || is.na(label[1]) || !nzchar(label[1])) {
        label <- .ClusterVariableLabel(object$DataWithClusters, variable)
      }
      as.character(label[1])
    }, character(1))
    if (glyph_colour %in% c("Cluster", object$ClusterVariableName %||% "Cluster")) {
      clusters <- .ClusterFactor(parts$clusters)
      colours <- .SciDataNamedValues(levels(clusters), fixed = c(Noise = "grey70"))
      colours <- unname(colours[as.character(clusters[df_Radar$NodeID])])
    } else {
      CheckColour(glyph_colour, "glyph_colour")
      colours <- glyph_colour
    }
    plot <- plot + ggnewscale::new_scale_fill() +
      ggplot2::geom_polygon(data = df_Radar,
        ggplot2::aes(x = .data$x, y = .data$y, group = .data$GlyphID,
          fill = .data$Variable),
        inherit.aes = FALSE, colour = colours,
        alpha = glyph_alpha, linewidth = glyph_linewidth) +
      ggplot2::scale_fill_manual(values = .SciDataNamedValues(vars_Model),
        limits = vars_Glyph, breaks = vars_Glyph, labels = variable_labels,
        name = "Variable", drop = FALSE)
    default_title <- "SOM node profiles"
  }
  if (isTRUE(points)) {
    CheckNumber(point_size, "point_size")
    df_Points <- .SOMMapPointData(object, data, n_nodes, seed)
    df_Points$.SOMX <- parts$pts[df_Points$SOM_Node, 1] + df_Points$.SOMJitterX
    df_Points$.SOMY <- parts$pts[df_Points$SOM_Node, 2] + df_Points$.SOMJitterY
    point_aes <- ggplot2::aes(x = .data$.SOMX, y = .data$.SOMY)
    colour_column <- is.character(point_colour) && length(point_colour) == 1L &&
      !is.na(point_colour) && point_colour %in% names(df_Points)
    if (colour_column) {
      if (point_colour %in% c("Cluster", object$ClusterVariableName %||% "Cluster")) {
        df_Points[[point_colour]] <- .ClusterFactor(df_Points[[point_colour]])
      }
      point_aes$colour <- ggplot2::aes(colour = .data[[point_colour]])$colour
      values <- df_Points[[point_colour]]
      label <- .ClusterVariableLabel(df_Points, point_colour)
      if (is.numeric(values) && !is.factor(values)) {
        plot <- plot + ggplot2::scale_colour_viridis_c(name = label)
      } else if (is.character(values) || is.factor(values) || is.logical(values)) {
        levels <- if (is.factor(values)) levels(values) else sort(unique(as.character(values[!is.na(values)])))
        plot <- plot + ggplot2::scale_colour_manual(
          values = .SciDataNamedValues(levels, fixed = c(Noise = "grey70")), name = label)
      } else stop("point_colour column must be numeric, character, factor or logical.", call. = FALSE)
    } else CheckColour(point_colour, "point_colour")
    alpha_column <- is.character(point_alpha) && length(point_alpha) == 1L &&
      !is.na(point_alpha) && point_alpha %in% names(df_Points)
    if (alpha_column) {
      if (!is.numeric(df_Points[[point_alpha]])) stop("point_alpha column must be numeric.", call. = FALSE)
      point_aes$alpha <- ggplot2::aes(alpha = .data[[point_alpha]])$alpha
      plot <- plot + ggplot2::scale_alpha_continuous(range = c(0.1, 1),
        name = .ClusterVariableLabel(df_Points, point_alpha))
    } else CheckNumber(point_alpha, "point_alpha", 1)
    point_args <- list(mapping = point_aes, data = df_Points,
      inherit.aes = FALSE, size = point_size)
    if (!colour_column) point_args$colour <- point_colour
    if (!alpha_column) point_args$alpha <- point_alpha
    plot <- plot + do.call(ggplot2::geom_point, point_args)
    default_title <- "Individuals on the SOM"
  }
  if (length(highlight_nodes)) {
    highlight_nodes <- unique(as.integer(highlight_nodes))
    if (anyNA(highlight_nodes) || any(highlight_nodes < 1L | highlight_nodes > n_nodes)) {
      stop("highlight_nodes must be node IDs between 1 and ", n_nodes, ".", call. = FALSE)
    }
    # A black outline on a white halo shows on every fill and cannot be
    # mistaken for a cluster border or a cluster colour.
    df_Highlight <- df_Shapes[df_Shapes$NodeID %in% highlight_nodes, , drop = FALSE]
    highlight_aes <- ggplot2::aes(x = .data$x, y = .data$y, group = .data$NodeID)
    plot <- plot +
      ggplot2::geom_polygon(data = df_Highlight, highlight_aes, inherit.aes = FALSE,
        fill = NA, colour = "white", linewidth = 2.4) +
      ggplot2::geom_polygon(data = df_Highlight, highlight_aes, inherit.aes = FALSE,
        fill = NA, colour = "black", linewidth = 1)
  }
  .ClusterCleanPlotLabels(plot +
    ggplot2::coord_equal() +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(8, 8, 8, 8)) +
    ggplot2::labs(title = if (is.null(title)) default_title else title))
}

# Scale rows with the model's frozen training preprocessing, as ProjectCluster()
# does, and return them in the SOM's column order.
.SOMScaledRows <- function(object, data) {
  z_vars <- object$ZScoreVars
  if (is.null(z_vars)) z_vars <- paste0("Z_", object$vars_used)
  if (identical(object$Specification$preprocessing$ZScoreType, "PreZScored")) {
    missing_vars <- setdiff(z_vars, names(data))
    if (length(missing_vars)) {
      stop("data is missing required pre-zscored columns: ",
        paste(missing_vars, collapse = ", "), call. = FALSE)
    }
    z <- data[, z_vars, drop = FALSE]
  } else {
    missing_vars <- setdiff(object$vars_used, names(data))
    if (length(missing_vars)) {
      stop("data is missing clustering variable(s): ",
        paste(missing_vars, collapse = ", "), call. = FALSE)
    }
    z <- ProjectZScore(data = data, variables = object$vars_used,
      parameters = object$ZScoreObject, ParameterInputType = "ZScoreObj",
      names_prefix = "Z_")$ZScores[, z_vars, drop = FALSE]
  }
  z <- as.matrix(z)
  colnames(z) <- colnames(object$ModelInfo_SOM$som_codes)
  z
}

#' Explain participants' SOM + Mclust assignments
#'
#' @description Shows how a participant's cluster is reached: their
#' best-matching SOM node (hard assignment), the nearest nodes used by soft
#' assignment with their distances and weights, each of those nodes' Mclust
#' cluster probabilities, and the blended soft probabilities. Everything is
#' computed with the model's own settings, so the results reproduce the
#' model's `Cluster_Hard`, `Cluster_Soft`, `SoftProb_*` and boundary flags.
#' @param object A model from [CreateClusterModel_SOM_MClust()].
#' @param row Row number(s) to explain: rows of `data`, or of the training
#'   data (`object$DataWithClusters`) when `data` is `NULL`.
#' @param data Optional new data. Rows are scaled with the frozen training
#'   preprocessing, as [ProjectCluster()] does. `NULL` explains training
#'   participants.
#' @details Soft probabilities are a weighted average of the nearest nodes'
#'   Mclust probabilities, \eqn{p_c = \sum_i w_i q_{ic}}, where the weights
#'   \eqn{w_i} sum to one and come from the model's `soft_kernel`: inverse
#'   squared distance to the node prototype, or a Gaussian kernel with the
#'   bandwidth stored at training. This is fuzzy k-nearest-neighbour
#'   classification with SOM node prototypes as the neighbours. A participant
#'   is a boundary participant when the margin between their two largest
#'   probabilities is below `boundary_margin_threshold` or their normalized
#'   entropy is above `boundary_entropy_threshold`. Distances are Euclidean, on
#'   the scale the SOM was trained on.
#' @return An object of class `SOMAssignmentExplanation`: a list with
#'   \describe{
#'     \item{person}{One row per explained row: `Row`, best-matching node
#'       (`SOM_Node`, `SOM_Distance`, `NodeN` training participants on it),
#'       `Cluster_Hard`, `Cluster_Soft`, `SoftMargin`, `SoftEntropy`,
#'       `Flag_BoundaryParticipant`, `BoundaryReason`, `SoftProb_*`, and
#'       `Cluster` under the model's `assignment` rule.}
#'     \item{nodes}{One row per explained row and nearest node: `Row`, `Rank`,
#'       `NodeID`, `Distance`, `Weight`, the node's cluster (`NodeCluster`),
#'       `NodeN`, and the node's Mclust probabilities `NodeProb_*`.}
#'     \item{settings}{The assignment settings used.}
#'   }
#'   Printing it writes the explanation out. Pass `nodes$NodeID` to
#'   [PlotSOMMap()]'s `highlight_nodes` to show the nodes on the map.
#' @examples
#' \donttest{
#' data(SimulatedPhenotypeData)
#' df_Training <- dplyr::filter(SimulatedPhenotypeData, .data$Cohort == "Training")
#' model <- CreateClusterModel_SOM_MClust(
#'   df_Training, paste0("Var", 1:4), method = "finalize",
#'   final_model = 1, final_k = 3, som_xdim = 6, som_ydim = 6
#' )
#' explanation <- ExplainSOMAssignment(model, row = 1)
#' explanation
#' PlotSOMMap(model, highlight_nodes = explanation$nodes$NodeID)
#' }
#' @export
ExplainSOMAssignment <- function(object, row, data = NULL) {
  if (!is.null(object$ProjectionParameters)) {
    parameters <- object$ProjectionParameters
    parameters$settings <- object$Specification$projection %||% parameters$settings
    if (!isTRUE(parameters$som)) stop("ExplainSOMAssignment() needs a SOM model.", call. = FALSE)
    df_Source <- data %||% object$DataWithClusters
    if (is.null(df_Source)) stop("Training rows were removed; supply data to explain new assignments.", call. = FALSE)
    if (missing(row) || !is.numeric(row) || anyNA(row) || !length(row) ||
        any(!is.finite(row)) || any(row != floor(row)) || any(row < 1 | row > nrow(df_Source)))
      stop("row must contain valid row numbers.", call. = FALSE)
    observed <- object$Specification$projection$observed_variables %||% parameters$variables
    x <- .ClusterObservedMatrix(parameters, df_Source[row, , drop = FALSE], observed)
    if (any(!is.finite(x))) stop("Rows have missing observed clustering variables.", call. = FALSE)
    scored <- .ClusterSOMScore(parameters, x, observed)
    if (!parameters$probabilistic) {
      distances <- .HierarchicalMedoidDistances(x, parameters$codes[, match(observed, parameters$variables), drop = FALSE], "euclidean")
      k <- min(parameters$settings$soft_n_nodes %||% 3L, ncol(distances))
      df_Nodes <- dplyr::bind_rows(lapply(seq_along(row), function(i) {
        nodes <- order(distances[i, ])[seq_len(k)]
        tibble::tibble(Row = row[i], Rank = seq_len(k), NodeID = nodes,
          Distance = distances[i, nodes], NodeCluster = parameters$nodes$Cluster[nodes],
          NodeN = parameters$nodes$NodeN[nodes])
      }))
      settings <- parameters$settings
      settings$observed_variables <- observed
      settings$masked_variables <- setdiff(parameters$variables, observed)
      settings$probabilities_unavailable <- TRUE
      return(structure(list(person = tibble::tibble(Row = row, SOM_Node = scored$node,
        SOM_Distance = scored$main, Cluster = scored$cluster), nodes = df_Nodes,
        settings = settings), class = "SOMAssignmentExplanation"))
    }
    soft <- scored$soft
    df_Nodes <- dplyr::bind_rows(lapply(seq_along(row), function(i) tibble::tibble(
      Row = row[i], Rank = seq_len(ncol(soft$nearest)), NodeID = soft$nearest[i, ],
      Distance = soft$distance[i, ], Weight = soft$weights[i, ],
      NodeCluster = parameters$nodes$Cluster[soft$nearest[i, ]],
      NodeN = parameters$nodes$NodeN[soft$nearest[i, ]])))
    settings <- parameters$settings
    settings$observed_variables <- observed
    settings$masked_variables <- setdiff(parameters$variables, observed)
    return(structure(list(person = tibble::tibble(Row = row, SOM_Node = scored$node,
      SOM_Distance = scored$main, Cluster = scored$cluster, Cluster_Hard = parameters$nodes$Cluster[scored$node],
      Cluster_Soft = soft$cluster, NodeN = parameters$nodes$NodeN[scored$node], SoftMargin = soft$margin,
      SoftEntropy = soft$entropy, Flag_BoundaryParticipant = soft$boundary, BoundaryReason = soft$reason), nodes = df_Nodes,
      settings = settings), class = "SOMAssignmentExplanation"))
  }
  parts <- .SOMMapModelParts(object, "ExplainSOMAssignment")
  prob_cols <- grep("^NodeProb_[0-9]+$", names(parts$node_df), value = TRUE)
  if (!length(prob_cols) || is.null(object$ModelInfo_SOM$som_model)) {
    stop("ExplainSOMAssignment() needs a model from CreateClusterModel_SOM_MClust().",
      call. = FALSE)
  }
  source_data <- if (is.null(data)) object$DataWithClusters else data
  if (!is.data.frame(source_data)) stop("data must be a data frame.", call. = FALSE)
  if (missing(row) || !is.numeric(row) || !length(row) || any(!is.finite(row)) ||
      any(row != round(row)) || any(row < 1 | row > nrow(source_data))) {
    stop("row must contain row numbers between 1 and ", nrow(source_data), ".",
      call. = FALSE)
  }
  row <- as.integer(row)
  zmat <- .SOMScaledRows(object, source_data[row, , drop = FALSE])
  incomplete <- !stats::complete.cases(zmat)
  if (any(incomplete)) {
    stop("Row(s) ", paste(row[incomplete], collapse = ", "),
      " have missing clustering variables, so they are not assigned to a SOM node.",
      call. = FALSE)
  }

  spec <- object$Specification$projection
  Setting <- function(name, default) if (is.null(spec[[name]])) default else spec[[name]]
  settings <- list(
    assignment = Setting("assignment", "hard"),
    soft_n_nodes = as.integer(Setting("soft_n_nodes", 3L)),
    soft_kernel = Setting("soft_kernel", "inverse"),
    soft_bandwidth = spec$soft_bandwidth,
    boundary_margin_threshold = Setting("boundary_margin_threshold", 0.20),
    boundary_entropy_threshold = Setting("boundary_entropy_threshold", 0.60))
  soft <- .SOMSoftProjection(zmat, parts$codes, parts$node_df,
    n_nodes = settings$soft_n_nodes,
    margin_threshold = settings$boundary_margin_threshold,
    entropy_threshold = settings$boundary_entropy_threshold,
    soft_kernel = settings$soft_kernel, soft_bandwidth = settings$soft_bandwidth)
  mapping <- kohonen::map(object$ModelInfo_SOM$som_model, newdata = zmat)
  bmu <- mapping$unit.classif
  node_prob <- as.matrix(parts$node_df[, prob_cols, drop = FALSE])

  person <- tibble::tibble(
    Row = row, SOM_Node = bmu, SOM_Distance = sqrt(mapping$distances),
    NodeN = parts$node_n[bmu], Cluster_Hard = parts$clusters[bmu],
    Cluster_Soft = soft$cluster, SoftMargin = soft$margin,
    SoftEntropy = soft$entropy, Flag_BoundaryParticipant = soft$boundary,
    BoundaryReason = soft$reason)
  for (j in seq_along(prob_cols)) person[[paste0("SoftProb_", j)]] <- soft$probability[, j]
  person$Cluster <- if (identical(settings$assignment, "soft")) {
    person$Cluster_Soft
  } else person$Cluster_Hard

  nodes <- dplyr::bind_rows(lapply(seq_along(row), function(i) {
    ids <- soft$nearest[i, ]
    out <- tibble::tibble(Row = row[[i]], Rank = seq_along(ids), NodeID = ids,
      Distance = soft$distance[i, ], Weight = soft$weights[i, ],
      NodeCluster = parts$clusters[ids], NodeN = parts$node_n[ids])
    for (j in seq_along(prob_cols)) out[[paste0("NodeProb_", j)]] <- node_prob[ids, j]
    out
  }))
  structure(list(person = person, nodes = nodes, settings = settings),
    class = "SOMAssignmentExplanation")
}

#' @export
print.SOMAssignmentExplanation <- function(x, digits = 2, ...) {
  s <- x$settings
  if (length(s$observed_variables)) cat("Variables used: ", paste(s$observed_variables, collapse = ", "), "\n", sep = "")
  if (length(s$masked_variables)) cat("Masked variables: ", paste(s$masked_variables, collapse = ", "), "\n", sep = "")
  if (isTRUE(s$probabilities_unavailable)) {
    cat("SOM assignment: frozen best-matching node labels; membership probabilities unavailable.\n")
    print(x$person)
    print(x$nodes)
    return(invisible(x))
  }
  weights <- if (identical(s$soft_kernel, "gaussian")) {
    sprintf("Gaussian kernel, bandwidth %.2f", s$soft_bandwidth)
  } else "inverse squared distance"
  cat(sprintf("SOM + Mclust assignment (%s assignment). Soft weights: %s, %d nearest nodes.\n",
    s$assignment, weights, s$soft_n_nodes))
  soft_cols <- grep("^SoftProb_", names(x$person), value = TRUE)
  for (i in seq_len(nrow(x$person))) {
    p <- x$person[i, ]
    cat(sprintf("\nRow %d: best-matching node %d (Cluster %d, %d training participant%s), distance %.2f\n",
      p$Row, p$SOM_Node, p$Cluster_Hard, p$NodeN, if (isTRUE(p$NodeN == 1)) "" else "s",
      p$SOM_Distance))
    nodes <- x$nodes[x$nodes$Row == p$Row, , drop = FALSE]
    prob_cols <- grep("^NodeProb_", names(nodes), value = TRUE)
    shown <- data.frame(Rank = nodes$Rank, Node = nodes$NodeID,
      Distance = round(nodes$Distance, digits), Weight = round(nodes$Weight, digits),
      Cluster = nodes$NodeCluster, Participants = nodes$NodeN)
    for (column in prob_cols) {
      shown[[paste0("P(", sub("^NodeProb_", "", column), ")")]] <- round(nodes[[column]], digits)
    }
    print(shown, row.names = FALSE)
    probabilities <- unlist(p[soft_cols])
    cat("Soft probabilities: ", paste(sprintf("Cluster %d %.2f", seq_along(probabilities),
      probabilities), collapse = ", "), "\n", sep = "")
    cat(sprintf("Hard cluster %d, soft cluster %d. Margin %.2f, entropy %.2f: %s.\n",
      p$Cluster_Hard, p$Cluster_Soft, p$SoftMargin, p$SoftEntropy,
      if (isTRUE(p$Flag_BoundaryParticipant)) {
        paste0("boundary participant (", gsub("_", " ", p$BoundaryReason), ")")
      } else "not a boundary participant"))
  }
  invisible(x)
}
