#' Convert a finished ggplot to an interactive widget
#'
#' @param p A single ggplot. Existing Plotly, girafe and visNetwork widgets pass through. For a result list, extract the plot first.
#' @param engine Use automatic selection by default. Explicit choices preserve
#'   a requested widget type in functions offering multiple outputs.
#' @return A ggiraph widget for supported tile maps, networks or annotated points,
#'   a Plotly widget for other ggplots, or the original widget if already interactive.
#' @details Add scales, titles and layers before conversion. For tile maps with
#'   mapped text and optional labels, ggiraph keeps the grid and annotations
#'   aligned. For PlotDirectionalHeatmaps(), use auto or girafe to preserve
#'   the separate fill scales and hover over cells, including significance stars.
#'   Plotly cannot render these multiple fill scales.
#'   ggiraph also preserves boxed annotations on point plots. Supported
#'   node-link graphs and rainclouds use ggiraph so that edges and distribution
#'   layers stay visible while points show their values.
#'   Metabolite treemaps use native Plotly tiles with the original counts.
#'   Other plots use Plotly for zooming and trace selection. Spider charts use
#'   native polar traces unless faceted or modified with extra layers or themes.
#'   With embedded text, only that text is requested. Layers without it can
#'   remain static. Without embedded text Plotly uses its usual hover fields.
#'   To request Plotly directly use `plotly::ggplotly(p, tooltip = "text")`.
#'   Review identifiers in hover fields before sharing a widget.
#' @examples
#' if (requireNamespace("plotly", quietly = TRUE)) {
#'   p <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg, text = rownames(mtcars))) +
#'     ggplot2::geom_point()
#'   MakeInteractive(p)
#' }
#' @export
MakeInteractive <- function(p, engine = c("auto", "plotly", "girafe")) {
  engine <- match.arg(engine)
  if (inherits(p, c("plotly", "girafe", "visNetwork"))) return(p)
  if (!inherits(p, "ggplot") || inherits(p, "patchwork")) {
    stop("Supply a single ggplot, extracting it from the result if needed.", call. = FALSE)
  }
  if (isTRUE(attr(p, "scidr_cluster_flows", exact = TRUE))) {
    if (engine == "girafe") stop("Use auto for cluster flows.")
    if (!requireNamespace("plotly", quietly = TRUE)) stop("Install plotly for cluster flows.")
    models <- split(p$data, p$data$Model, drop = TRUE)
    widget <- plotly::plot_ly()
    for (i in seq_along(models)) {
      df_Model <- models[[i]]
      by_k <- split(df_Model, df_Model$k, drop = TRUE)
      paths <- by_k[[1]]$path
      dimensions <- lapply(names(by_k), function(k) {
        df_Level <- by_k[[k]]
        list(label = paste(names(models)[i], "k =", k),
             values = as.character(df_Level$Cluster[match(paths, df_Level$path)]))
      })
      widget <- plotly::add_trace(widget, type = "parcats", dimensions = dimensions,
        counts = by_k[[1]]$n, hoveron = "category", hoverinfo = "count",
        domain = list(y = 1 - c(i, i - 0.9) / length(models)))
    }
    return(widget)
  }
  panels <- attr(p, "scidr_panels", exact = TRUE)
  if (!is.null(panels)) {
    if (engine == "girafe") stop("Use auto to convert assembled panels.")
    if (!requireNamespace("plotly", quietly = TRUE)) stop("Install plotly for panels.")
    widgets <- lapply(panels$plots, MakeInteractive, engine = "plotly")
    return(plotly::subplot(unname(widgets), nrows = panels$rows, titleX = TRUE, titleY = TRUE))
  }
  spider <- attr(p, "scidr_spider", exact = TRUE)
  if (!is.null(spider) && engine != "girafe" && inherits(p$facet, "FacetNull") &&
      length(p$layers) == spider$layer_count && identical(p$theme, spider$original_theme) &&
      requireNamespace("plotly", quietly = TRUE)) {
    spider$original_theme <- NULL
    spider$layer_count <- NULL
    return(do.call(ScidrSpiderWidget, c(list(p = p), spider)))
  }
  df_Cells <- attr(p, "scidr_directional_cells", exact = TRUE)
  if (!is.null(df_Cells)) {
    if (engine == "plotly") {
      stop("Plotly drops directional heatmap tiles. Use auto or girafe.", call. = FALSE)
    }
    if (!requireNamespace("ggiraph", quietly = TRUE) ||
        !requireNamespace("htmlwidgets", quietly = TRUE)) {
      stop("Install ggiraph and htmlwidgets for directional heatmaps.", call. = FALSE)
    }
    # Leave ggnewscale's layers intact. A final overlay covers the stars too.
    p <- p + ggiraph::geom_tile_interactive(
      data = df_Cells, inherit.aes = FALSE, show.legend = FALSE,
      mapping = ggplot2::aes(x = .data$XOrder, y = .data$YOrder, tooltip = .data$HoverText),
      fill = "transparent", colour = NA
    )
    # SVG renders transparent tiles as unpainted rectangles.
    return(htmlwidgets::onRender(ggiraph::girafe(ggobj = p),
      "function(el){el.querySelectorAll('rect[title]').forEach(r=>r.style.pointerEvents='all')}"))
  }
  geoms <- vapply(p$layers, function(layer) class(layer$geom)[1], character(1))
  if ("GeomTreemap" %in% geoms && engine != "girafe" &&
      all(c("Tile", "Class", "Count") %in% names(p$data)) && !is.null(p$mapping$text)) {
    if (!requireNamespace("plotly", quietly = TRUE)) stop("Install plotly for treemaps.")
    classes <- unique(as.character(p$data$Class))
    ids <- paste0("class-", seq_along(classes))
    return(plotly::plot_ly(
      type = "treemap", ids = c(ids, paste0("tile-", seq_len(nrow(p$data)))),
      labels = c(classes, as.character(p$data$Tile)),
      parents = c(rep("", length(ids)), ids[match(p$data$Class, classes)]),
      values = c(rep(0, length(ids)), p$data$Count),
      hovertext = c(ScidrHoverEscape(classes), rlang::eval_tidy(p$mapping$text, data = p$data)),
      hoverinfo = "text"
    ))
  }
  if (any(startsWith(geoms, "GeomInteractive"))) {
    if (engine == "plotly") stop("Supply standard ggplot layers for Plotly.", call. = FALSE)
    if (!requireNamespace("ggiraph", quietly = TRUE)) stop("Install ggiraph for interactive layers.")
    return(ggiraph::girafe(ggobj = p))
  }
  mappings <- lapply(p$layers, function(layer) {
    if (!is.null(layer$mapping$text)) return(layer$mapping$text)
    if (isTRUE(layer$inherit.aes)) return(p$mapping$text)
    NULL
  })
  has_text <- !vapply(mappings, is.null, logical(1))
  tiles <- geoms == "GeomTile"
  tile_map <- any(tiles & has_text) &&
    all(geoms %in% c("GeomTile", "GeomText", "GeomSegment")) &&
    all(vapply(p$layers, function(layer) inherits(layer$stat, "StatIdentity"), logical(1)))

  if (tile_map) mappings[geoms == "GeomSegment"] <- list(NULL)

  # Plotly drops GeomLabel annotations, including SOM boundary cutoffs.
  labelled_points <- any(geoms == "GeomLabel") && any(geoms == "GeomPoint" & has_text) &&
    all(geoms[has_text] == "GeomPoint") &&
    all(geoms %in% c("GeomPoint", "GeomLabel", "GeomHline", "GeomVline"))
  network <- inherits(p, "ggraph") && any(geoms == "GeomPoint" & has_text)
  rain <- any(geoms == "GeomPointSorted" & has_text) && "GeomHalfViolin" %in% geoms
  if (rain) mappings[geoms != "GeomPointSorted"] <- list(NULL)
  if (network) mappings[geoms != "GeomPoint"] <- list(NULL)
  if (engine == "girafe" && !tile_map && !labelled_points && !network && !rain) {
    stop("Use auto for plots without supported tile or annotated point layers.", call. = FALSE)
  }
  if (engine != "plotly" && (tile_map || labelled_points || network || rain)) {
    if (requireNamespace("ggiraph", quietly = TRUE)) {
      widget <- tryCatch(ScidrGirafeWidget(p, mappings), error = function(e) {
        if (engine == "girafe") stop(e)
        message("ggiraph conversion failed (", conditionMessage(e), "). Trying Plotly.")
        NULL
      })
      if (!is.null(widget)) return(widget)
    } else {
      if (engine == "girafe") stop("Install ggiraph for this conversion.", call. = FALSE)
      message("Install ggiraph to preserve annotations. Trying Plotly.")
    }
  }
  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop("Install plotly to convert this plot.", call. = FALSE)
  }
  plotly::ggplotly(p, tooltip = if (any(has_text)) "text" else "all")
}

ScidrGirafeWidget <- function(p, mappings) {
  # Rebuild layers because ggplot copies can share mutable ggproto objects.
  p$mapping$text <- NULL
  for (i in seq_along(p$layers)) {
    layer <- p$layers[[i]]
    if (is.null(mappings[[i]])) next
    mapping <- layer$mapping
    if (is.null(mapping)) mapping <- ggplot2::aes()
    mapping$text <- NULL
    mapping$tooltip <- mappings[[i]]
    constructor <- if (inherits(layer$geom, "GeomTile")) {
      ggiraph::geom_tile_interactive
    } else if (inherits(layer$geom, c("GeomPoint", "GeomPointSorted"))) {
      ggiraph::geom_point_interactive
    } else {
      ggiraph::geom_text_interactive
    }
    df_Layer <- if (inherits(layer$data, "waiver")) NULL else layer$data
    args <- list(mapping = mapping, data = df_Layer, position = layer$position,
                 inherit.aes = layer$inherit.aes, show.legend = layer$show.legend)
    p$layers[[i]] <- do.call(constructor, c(args, layer$aes_params, layer$geom_params))
  }
  ggiraph::girafe(ggobj = p)
}

ScidrHoverEscape <- function(x) {
  x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

ScidrHoverField <- function(label, value, probability = FALSE) {
  if (!length(value)) return("")
  keep <- !is.na(value) & nzchar(trimws(value))
  if (is.numeric(value)) {
    keep <- keep & is.finite(value)
    if (probability) {
      value <- ifelse(value < 0.001, "< 0.001", sprintf("%.3f", value))
    } else if (!is.integer(value) && !identical(label, "Paired observations")) {
      value <- signif(value, 4)
    }
  }
  ifelse(keep, paste0("<br>", ScidrHoverEscape(label), ": ", ScidrHoverEscape(value)), "")
}

ScidrPairHover <- function(x, y, p, adjusted, measure, estimate, n = NULL) {
  paste0("<b>", ScidrHoverEscape(x), " \u00d7 ", ScidrHoverEscape(y), "</b>",
         ScidrHoverField(measure, estimate),
         ScidrHoverField("p", p, TRUE),
         ScidrHoverField("FDR-adjusted p", adjusted, TRUE),
         ScidrHoverField("Paired observations", n))
}

ScidrHoverInterval <- function(lower, upper) {
  ifelse(is.finite(lower) & is.finite(upper),
         paste0("<br>95% CI: ", signif(lower, 3), " to ", signif(upper, 3)), "")
}
