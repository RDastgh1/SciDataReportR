#' Calculate pairwise overlap between annotated sets
#'
#' @param data Long membership data. Blank and missing IDs are excluded.
#' @param pathway_var,member_var Pathway and feature identifier columns.
#' @param similarity_method Jaccard, overlap coefficient, or count.
#' @param min_shared_members Minimum shared identifiers for an edge.
#' @return An edge table with shared member IDs in a list column.
#' @export
#' @param member_subset Optional measured or leading-edge member IDs. Default uses all supplied memberships.
#' @param cluster_cutoff Optional complete-link similarity threshold. Returns nodes with within-cluster shared and unique members and maximum mean similarity representative, edges, similarity matrix and parameters.
#' @examples
#' df_members <- data.frame(Set = c("A", "B", "C"), Member = c(1, 1, 2))
#' overlap <- CalculatePathwayOverlap(df_members, "Set", "Member", cluster_cutoff = .5)
#' overlap$nodes
CalculatePathwayOverlap <- function(data, pathway_var, member_var,
                                    similarity_method = c("jaccard", "overlap", "count"),
                                    min_shared_members = 1L, member_subset = NULL,
                                    cluster_cutoff = NULL) {
  if (!is.null(member_subset)) data <- data[data[[member_var]] %in% member_subset, , drop = FALSE]
  similarity_method <- match.arg(similarity_method)
  if (!is.data.frame(data) || !all(c(pathway_var, member_var) %in% names(data)) ||
    length(min_shared_members) != 1L || !is.numeric(min_shared_members) ||
    !is.finite(min_shared_members) || min_shared_members < 1 ||
    min_shared_members != floor(min_shared_members)) {
    stop("Invalid membership columns or threshold.")
  }
  sets <- as.character(data[[pathway_var]])
  ids <- as.character(data[[member_var]])
  ok <- !is.na(sets) & !is.na(ids) & nzchar(trimws(sets)) & nzchar(trimws(ids))
  members <- lapply(split(ids[ok], sets[ok]), unique)
  empty <- tibble::tibble(
    From = character(), To = character(), SharedCount = integer(),
    Weight = numeric(), Members = list()
  )
  if (!is.null(cluster_cutoff)) {
    if (!length(members) || similarity_method == "count" || cluster_cutoff <= 0 || cluster_cutoff > 1) stop("Clustering requires nonempty sets and a normalized cutoff in (0,1].")
    df_edges <- CalculatePathwayOverlap(data, pathway_var, member_var, similarity_method, 1L)
    keys <- names(members)
    similarity <- diag(length(keys))
    dimnames(similarity) <- list(keys, keys)
    pair <- cbind(df_edges$From, df_edges$To)
    if (nrow(pair)) {
      similarity[pair] <- df_edges$Weight
      similarity[pair[, 2:1, drop = FALSE]] <- df_edges$Weight
    }
    groups <- if (length(keys) == 1) 1L else stats::cutree(stats::hclust(stats::as.dist(1 - similarity), method = "complete"), h = 1 - cluster_cutoff)
    df_clusters <- dplyr::bind_rows(lapply(split(keys, groups), function(ids) {
      representative <- ids[which.max(rowMeans(similarity[ids, ids, drop = FALSE]))]
      tibble::tibble(
        Pathway = ids, SetSize = unname(lengths(members[ids])), Cluster = unname(groups[match(ids, keys)]), Representative = representative,
        Shared = list(Reduce(intersect, members[ids])),
        Unique = lapply(ids, function(k) setdiff(members[[k]], unlist(members[setdiff(ids, k)])))
      )
    }))
    return(list(
      nodes = df_clusters, edges = df_edges[df_edges$SharedCount >= min_shared_members, ],
      Similarity = similarity, Members = members, Parameters = list(method = similarity_method, linkage = "complete", cutoff = cluster_cutoff, subset = member_subset)
    ))
  }
  if (length(members) < 2L) {
    return(empty)
  }
  rows <- lapply(seq_len(length(members) - 1L), function(i) {
    a <- members[[i]]
    dplyr::bind_rows(lapply(seq.int(i + 1L, length(members)), function(j) {
      b <- members[[j]]
      shared <- intersect(a, b)
      n <- length(shared)
      if (n < min_shared_members) {
        return(NULL)
      }
      weight <- switch(similarity_method,
        jaccard = n / (length(a) + length(b) - n),
        overlap = n / min(length(a), length(b)),
        count = n
      )
      tibble::tibble(
        From = names(members)[i], To = names(members)[j], SharedCount = n,
        Weight = weight, Members = list(shared)
      )
    }))
  })
  dplyr::bind_rows(empty, rows)
}

#' Plot pathway enrichment from a standardized results table
#' @param data One row per pathway or pathway and outcome.
#' @param pathway_var,effect_var,metric_var Display label, numeric effect and significance columns.
#' @param plot_type Plot geometry.
#' @param size_var,outcome_var Optional size column or required matrix outcome column.
#' @param outline_metric,cutoff Significance column and inclusive threshold for outlines.
#' @param signed Draw a zero reference for signed bar plots.
#' @param fill_var Column used for bar color.
#' @param outline_width Width of significant bar borders. Specify explicitly to outline significant points.
#' @param tooltip_var Optional tooltip for interactive conversion.
#' @param reorder Order by effect for dot and bar plots.
#' @return A ggplot without filtering the supplied results.
#' @export
#' @param collection_var Optional column to split into a named plot list.
#' @param max_pathways,wrap_width Maximum unique sets ordered by lowest metric and optional label width.
#' @param limits Shared numeric limits from CalculatePathwayLimits.
PlotPathwayEnrichment <- function(data, pathway_var, effect_var, metric_var = "FDR",
                                  plot_type = c("bubble", "barplot", "matrix", "volcano"),
                                  size_var = NULL, outcome_var = NULL, outline_metric = metric_var,
                                  cutoff = 0.05, signed = FALSE, fill_var = metric_var,
                                  outline_width = 0.65, tooltip_var = NULL, reorder = TRUE,
                                  collection_var = NULL, max_pathways = NULL, wrap_width = NULL,
                                  limits = NULL) {
  if (!is.null(collection_var)) {
    if (!collection_var %in% names(data) || anyNA(data[[collection_var]])) stop("Invalid collection identifiers.")
    return(lapply(split(data, data[[collection_var]], drop = TRUE), function(df_group) {
      PlotPathwayEnrichment(
        df_group, pathway_var, effect_var, metric_var, plot_type, size_var, outcome_var,
        outline_metric, cutoff, signed, fill_var, outline_width, tooltip_var, reorder, NULL, max_pathways, wrap_width, limits
      )
    }))
  }
  if (!is.null(max_pathways)) {
    ids <- utils::head(unique(data[[pathway_var]][order(data[[metric_var]])]), max_pathways)
    data <- data[data[[pathway_var]] %in% ids, , drop = FALSE]
  }
  if (!is.null(limits) || !is.null(wrap_width)) {
    plot_type <- match.arg(plot_type)
    p <- PlotPathwayEnrichment(
      data, pathway_var, effect_var, metric_var, plot_type, size_var, outcome_var,
      outline_metric, cutoff, signed, fill_var, outline_width, tooltip_var, reorder
    )
    if (!is.null(wrap_width) && plot_type != "volcano") p <- p + ggplot2::scale_y_discrete(labels = function(x) stringr::str_wrap(x, wrap_width))
    if (plot_type != "matrix") p <- p + ggplot2::coord_cartesian(xlim = limits$x_limits, ylim = if (plot_type == "volcano") limits$y_limits)
    if (!is.null(limits$size_limits)) p <- p + ggplot2::scale_size_continuous(limits = limits$size_limits)
    if (!is.null(limits$color_limits)) {
      p <- p + switch(plot_type,
        matrix = ggplot2::scale_fill_gradient2(limits = limits$color_limits),
        barplot = ggplot2::scale_fill_viridis_c(limits = limits$color_limits),
        ggplot2::scale_colour_viridis_c(limits = limits$color_limits)
      )
    }
    return(p)
  }
  plot_type <- match.arg(plot_type)
  vars_all <- c(
    pathway_var, effect_var, size_var, outcome_var, outline_metric, tooltip_var,
    if (plot_type == "barplot") fill_var else if (plot_type != "matrix") metric_var
  )
  if (!is.data.frame(data) || !all(vars_all %in% names(data)) ||
    !is.numeric(data[[effect_var]]) || (plot_type %in% c("bubble", "volcano") &&
    !is.numeric(data[[metric_var]]))) {
    stop("Check pathway result columns.")
  }
  if (!is.null(outline_metric)) {
    value <- data[[outline_metric]]
    data$IsSignificant <- !is.na(value) & value <= cutoff
  }
  if (plot_type == "matrix") {
    if (is.null(outcome_var) || anyDuplicated(data[c(pathway_var, outcome_var)])) {
      stop("Provide one row per pathway and outcome.")
    }
    return(ggplot2::ggplot(data, ggplot2::aes(.data[[outcome_var]], .data[[pathway_var]])) +
      ggplot2::geom_tile(ggplot2::aes(fill = .data[[effect_var]]), color = "white", linewidth = 0.3) +
      ggplot2::theme_bw() +
      ggplot2::labs(x = NULL, y = NULL, fill = FeatureDisplayLabel(effect_var, data)))
  }
  mapping <- ggplot2::aes(x = .data[[effect_var]], y = .data[[pathway_var]])
  if (reorder) mapping$y <- ggplot2::aes(y = stats::reorder(.data[[pathway_var]], .data[[effect_var]]))$y
  if (plot_type == "volcano") mapping$y <- ggplot2::aes(y = -log10(pmax(.data[[metric_var]], .Machine$double.xmin)))$y
  if (!is.null(tooltip_var)) mapping$text <- ggplot2::aes(text = .data[[tooltip_var]])$text
  if (plot_type != "barplot") {
    mapping$colour <- ggplot2::aes(colour = .data[[metric_var]])$colour
    if (!is.null(size_var)) mapping$size <- ggplot2::aes(size = .data[[size_var]])$size
    p <- ggplot2::ggplot(data, mapping)
    if (signed) p <- p + ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4)
    p <- p + ggplot2::geom_point()
    if (!missing(outline_width) && !is.null(outline_metric) && outline_width > 0 && any(data$IsSignificant)) {
      p <- p + ggplot2::geom_point(data = data[data$IsSignificant, , drop = FALSE],
        shape = 21, colour = "black", fill = NA, stroke = outline_width)
    }
    return(p + ggplot2::labs(
      x = FeatureDisplayLabel(effect_var, data), y = if (plot_type == "volcano") paste0("-log10(", metric_var, ")") else NULL
    ))
  }
  if (!"IsSignificant" %in% names(data)) data$IsSignificant <- FALSE
  mapping$fill <- ggplot2::aes(fill = !!rlang::sym(fill_var))$fill
  mapping$colour <- ggplot2::aes(colour = .data$IsSignificant)$colour
  mapping$linewidth <- ggplot2::aes(linewidth = .data$IsSignificant)$linewidth
  p <- ggplot2::ggplot(data, mapping)
  if (signed) p <- p + ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4)
  p + ggplot2::geom_col(alpha = 0.95) +
    PathwayOutlineScales(if (is.null(outline_metric)) metric_var else outline_metric, cutoff, outline_width) +
    ggplot2::labs(x = FeatureDisplayLabel(effect_var, data), y = NULL)
}
PathwayOutlineScales <- function(outline_metric, significance_outline_cutoff, outline_width) {
  outline_label <- paste0(outline_metric, " <= ", significance_outline_cutoff)
  list(
    ggplot2::scale_color_manual(
      values = c(`TRUE` = "#111111", `FALSE` = NA),
      breaks = TRUE, labels = outline_label, name = "Pathway significance",
      na.translate = FALSE
    ),
    ggplot2::scale_linewidth_manual(
      values = c(`TRUE` = outline_width, `FALSE` = 0),
      breaks = TRUE, labels = outline_label, name = "Pathway significance",
      guide = "none"
    )
  )
}

#' Plot pathway overlap from either omics network
#' @param network_data List of nodes and edges with pathway IDs and similarity weights.
#' @param seed Local layout seed.
#' @return A static ggplot retaining isolated nodes.
#' @export
#' @param color_var,size_var Node columns for colour (numeric centered at zero or discrete) and size.
#' @param layout,edge_width,wrap_width Force-directed fr or circle, optional edge width range and label width.
#' @param include,keep_isolates,representatives_only Optional node IDs, retain isolated nodes, or restrict to cluster representatives.
#' @param return_data Return Plot, included nodes and edges and excluded IDs.
PlotPathwayOverlapNetwork <- function(
  network_data, seed = 1L, color_var = NULL, size_var = NULL,
  layout = c("fr", "circle"), edge_width = NULL, wrap_width = NULL, include = NULL,
  keep_isolates = TRUE, representatives_only = FALSE, return_data = FALSE
) {
  layout <- match.arg(layout)
  if (!requireNamespace("igraph", quietly = TRUE) || !requireNamespace("ggraph", quietly = TRUE)) {
    stop("Install igraph and ggraph for pathway network plots.")
  }
  nodes <- network_data$nodes
  edges <- network_data$edges
  ids <- if ("PathwayID" %in% names(nodes)) nodes$PathwayID else nodes$Pathway
  if (!length(ids) || anyNA(ids) || anyDuplicated(ids)) stop("Supply unique pathway nodes.")
  labels <- if ("PathwayName" %in% names(nodes)) as.character(nodes$PathwayName) else as.character(ids)
  missing <- is.na(labels) | !nzchar(labels)
  labels[missing] <- as.character(ids[missing])
  if (!nrow(edges)) edges <- data.frame(From = character(), To = character(), Weight = numeric())
  if ("Source" %in% names(edges)) edges <- data.frame(From = edges$Source, To = edges$Target, Weight = edges$Similarity)
  if (!all(c("From", "To", "Weight") %in% names(edges)) || !all(c(edges$From, edges$To) %in% ids)) {
    stop("Every edge must match two nodes and have a weight.")
  }
  if (!all(c(color_var, size_var) %in% names(nodes))) stop("Unknown node attribute.")
  keep <- rep(TRUE, length(ids))
  if (!is.null(include)) keep <- ids %in% include
  if (representatives_only) keep <- keep & ids %in% nodes$Representative
  edges <- edges[edges$From %in% ids[keep] & edges$To %in% ids[keep], , drop = FALSE]
  if (!keep_isolates) keep <- keep & ids %in% c(edges$From, edges$To)
  if (!any(keep)) stop("No nodes selected.")
  if (!is.null(wrap_width)) labels <- stringr::str_wrap(labels, wrap_width)
  df_nodes <- data.frame(name = as.character(ids[keep]), Label = labels[keep])
  mapping <- ggplot2::aes()
  args <- list()
  if (is.null(color_var)) {
    args$colour <- "#41AB5D"
  } else {
    df_nodes$Colour <- nodes[[color_var]][keep]
    mapping$colour <- ggplot2::aes(colour = .data$Colour)$colour
  }
  if (is.null(size_var)) {
    args$size <- 4
  } else {
    df_nodes$Size <- nodes[[size_var]][keep]
    mapping$size <- ggplot2::aes(size = .data$Size)$size
  }
  graph <- igraph::graph_from_data_frame(edges[c("From", "To", "Weight")], directed = FALSE, vertices = df_nodes)
  p <- withr::with_seed(seed, ggraph::ggraph(graph, layout = layout)) +
    ggraph::geom_edge_link(ggplot2::aes(width = .data$Weight), alpha = 0.4) +
    do.call(ggraph::geom_node_point, c(list(mapping = mapping), args)) +
    ggraph::geom_node_text(ggplot2::aes(label = .data$Label), repel = TRUE, seed = seed, size = 3) +
    ggplot2::theme_void()
  if (is.numeric(df_nodes$Colour)) p <- p + ggplot2::scale_colour_gradient2(midpoint = 0)
  if (!is.null(edge_width)) p <- p + ggraph::scale_edge_width(range = edge_width)
  if (!is.null(color_var)) p <- p + ggplot2::labs(colour = FeatureDisplayLabel(color_var, nodes))
  if (!is.null(size_var)) p <- p + ggplot2::labs(size = FeatureDisplayLabel(size_var, nodes))
  if (return_data) {
    return(list(Plot = p, nodes = nodes[keep, , drop = FALSE], edges = edges, Excluded = ids[!keep]))
  }
  p
}

#' Calculate common pathway plot limits across prepared result tables
#' @param data Combined data frame of plotted results.
#' @param x_var,y_var,size_var,color_var Numeric columns to scale. NULL omits a scale.
#' @return A list of limits to pass to omics plotting functions.
#' @export
CalculatePathwayLimits <- function(data, x_var = NULL, y_var = NULL, size_var = NULL, color_var = NULL) {
  vars_scales <- c(x_var, y_var, size_var, color_var)
  if (!is.data.frame(data) || !all(vars_scales %in% names(data)) ||
    !all(vapply(data[vars_scales], is.numeric, logical(1)))) {
    stop("Select numeric scale columns.")
  }
  out <- list()
  if (!is.null(x_var)) out$x_limits <- PathwayRange(data[[x_var]])
  if (!is.null(y_var)) out$y_limits <- PathwayRange(data[[y_var]], TRUE)
  if (!is.null(size_var)) out$size_limits <- PathwayRange(data[[size_var]], TRUE)
  if (!is.null(color_var)) {
    values <- data[[color_var]]
    if (any(is.finite(values))) out$color_limits <- range(values[is.finite(values)])
  }
  out
}

#' Format leading-edge member identifiers
#' @param members List of character vectors, one per pathway.
#' @return Unique identifiers in input order separated by semicolons.
#' @export
FormatLeadingEdgeMembers <- function(members) {
  if (!is.list(members)) stop("Supply a list of pathway member vectors.")
  vapply(members, function(ids) {
    ids <- unique(as.character(ids))
    paste(ids[!is.na(ids) & nzchar(ids)], collapse = "; ")
  }, character(1))
}
PathwayRange <- function(x, include_zero = FALSE) {
  x <- x[is.finite(x)]

  if (length(x) == 0) {
    return(NULL)
  }

  limits <- range(x, na.rm = TRUE)

  if (isTRUE(include_zero)) {
    limits[1] <- min(0, limits[1], na.rm = TRUE)
    limits[2] <- max(0, limits[2], na.rm = TRUE)
  }

  if (limits[1] == limits[2]) {
    pad <- ifelse(limits[1] == 0, 1, abs(limits[1]) * 0.05)
    limits <- c(limits[1] - pad, limits[2] + pad)
  }

  limits
}
