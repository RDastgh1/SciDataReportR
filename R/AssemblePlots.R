#' Assemble ggplot objects into a unified multi-panel figure
#'
#' A SciDataReportR wrapper around \ifelse{latex}{\code{cowplot::plot_grid()}}{\code{\link[cowplot:plot_grid]{cowplot::plot_grid()}}} and
#' \ifelse{latex}{\code{cowplot::get_legend()}}{\code{\link[cowplot:get_legend]{cowplot::get_legend()}}}. Cowplot supplies the underlying grid layout,
#' alignment, panel-label, and shared-legend tools; `AssemblePlots()` packages
#' them into one reporting-oriented workflow.
#'
#' Compared with calling cowplot directly, `AssemblePlots()` accepts ggplots or
#' nested plot lists, removes `NULL` entries, estimates a layout automatically,
#' applies shared themes and layers, can use list names as missing titles,
#' collects and positions legends, and returns suggested figure dimensions or
#' layout metadata. This avoids repeating the same publication-figure setup
#' across SciDataReportR analyses while preserving full ggplot compatibility.
#'
#' Cowplot is used here because it provides predictable spacing and legend
#' behavior for publication-style figures.
#'
#' Supports:
#' - Named or unnamed plot lists
#' - Automatic row/column estimation
#' - Global themes
#' - Global ggplot layers/scales
#' - Shared legends
#' - Automatic NULL removal
#' - Suggested figure dimensions
#'
#' @param Plots A ggplot object or list of ggplot objects.
#' @param ncol Optional number of columns.
#' @param nrow Optional number of rows.
#' @param AutoLayout Logical; automatically estimate layout when
#'   `ncol` and `nrow` are not supplied.
#' @param RemoveNULL Logical; remove NULL plots before assembly.
#' @param CollectLegend Use the first plot's legend for all panels. Set to
#'   FALSE if the panels use different variables, palettes or legend labels.
#' @param LegendPosition Position of shared legend. One of
#'   `"top"`, `"bottom"`, `"left"`, `"right"`, or `"none"`.
#' @param LegendRelativeSize Relative size allocated to legend area.
#' @param Theme Optional global ggplot theme.
#' @param BaseFontSize Base font size applied globally.
#' @param GlobalTheme Optional additional theme applied globally.
#' @param GlobalLayers Optional list of ggplot layers/scales applied
#'   to all plots.
#' @param RemoveTitles Logical; remove plot titles globally.
#' @param UseNamesAsTitles Logical; use plot list names as titles when
#'   plot titles are missing.
#' @param Align Plot alignment passed to cowplot.
#' @param Axis Axis alignment passed to cowplot.
#' @param Labels Optional panel labels.
#' @param LabelSize Panel label font size.
#' @param SuggestedBaseWidth Base width per column used for suggested
#'   figure dimensions.
#' @param SuggestedBaseHeight Base height per row used for suggested
#'   figure dimensions.
#' @param ReturnMetadata Logical; if `TRUE`, returns plot plus metadata.
#' @param CommonLimits Use `"x"`, `"y"` or `"both"` to share axis limits.
#'   TRUE shares continuous axes and leaves categorical axes alone. To match
#'   point sizes or continuous colors, specify the scales together, e.g.,
#'   `c("x", "size", "color")` or `c("y", "fill")`. The default is FALSE.
#'   Use the same units and transformation in each panel. Axis limits use the
#'   plotted layers after applying `GlobalLayers`. Set manual limits consistently
#'   across panels or omit them. Only Cartesian axes are supported.
#'
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly rebuilds the panel grid from the individual plots. Shared legends and spacing can differ.
#'
#' @return
#' If `ReturnMetadata = FALSE`, returns a ggplot object.
#'
#' If `ReturnMetadata = TRUE`, returns a list containing:
#' \describe{
#'   \item{Plot}{Combined plot object}
#'   \item{nrow}{Estimated number of rows}
#'   \item{ncol}{Estimated number of columns}
#'   \item{SuggestedWidth}{Suggested figure width}
#'   \item{SuggestedHeight}{Suggested figure height}
#'   \item{NumPlots}{Number of plots}
#'   \item{CommonLimits}{Shared ranges in data units, when requested.}
#' }
#'
#' @references
#' Wilke C (2025). cowplot: Streamlined Plot Theme and Plot Annotations for
#' 'ggplot2'. R package version 1.2.0. \doi{10.32614/CRAN.package.cowplot}
#'
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' df_Labelled <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' p_Categorical <- PlotAssociations(df_Labelled, "Diagnosis", "Genotype")
#' p_Continuous <- PlotAssociations(df_Labelled, "age", "AXL")
#'
#' # Keep each association plot's own statistical annotation and legend.
#' AssemblePlots(
#'   list(
#'     "Diagnosis and genotype" = p_Categorical,
#'     "Age and AXL" = p_Continuous
#'   ),
#'   ncol = 2,
#'   CollectLegend = FALSE,
#'   Labels = c("A", "B")
#' )
#'
#' # Compare fuel economy across transmission types.
#' plots <- lapply(split(mtcars, mtcars$am), function(df_Cars) {
#'   ggplot2::ggplot(df_Cars, ggplot2::aes(wt, mpg)) +
#'     ggplot2::geom_point() +
#'     ggplot2::labs(x = "Weight (1,000 lb)", y = "Miles per gallon")
#' })
#' AssemblePlots(plots, CommonLimits = TRUE, Labels = c("Automatic", "Manual"))
#'
#' @export
#' @seealso [PlotGroupHeatmap()],
#'   [PlotGroupBoxplot()]
AssemblePlots <- function(
    Plots,
    ncol = NULL,
    nrow = NULL,
    AutoLayout = TRUE,
    RemoveNULL = TRUE,
    CollectLegend = TRUE,
    LegendPosition = "bottom",
    LegendRelativeSize = 0.08,
    Theme = ggplot2::theme_minimal(),
    BaseFontSize = 12,
    GlobalTheme = NULL,
    GlobalLayers = NULL,
    RemoveTitles = FALSE,
    UseNamesAsTitles = FALSE,
    Align = "hv",
    Axis = "tblr",
    Labels = NULL,
    LabelSize = 14,
    SuggestedBaseWidth = 4,
    SuggestedBaseHeight = 4,
    ReturnMetadata = FALSE,
    CommonLimits = FALSE
) {

  # Validate inputs

  if (inherits(Plots, "ggplot")) {
    Plots <- list(Plots)
  }

  if (!is.list(Plots)) {
    stop("Plots must be a ggplot object or list of ggplot objects.")
  }

  valid_positions <- c(
    "top",
    "bottom",
    "left",
    "right",
    "none"
  )

  if (!LegendPosition %in% valid_positions) {
    stop(
      "LegendPosition must be one of: ",
      paste(valid_positions, collapse = ", ")
    )
  }

  # Flatten nested lists

  flatten_plots <- function(x) {
    unlist(x, recursive = FALSE)
  }

  Plots <- flatten_plots(Plots)

  # Remove NULL plots

  if (RemoveNULL) {

    Plots <- Plots[
      !vapply(Plots, is.null, logical(1))
    ]
  }

  if (length(Plots) == 0) {
    stop("No valid plots found.")
  }

  # Validate ggplot objects

  valid_plots <- vapply(
    Plots,
    function(x) inherits(x, "ggplot"),
    logical(1)
  )

  if (!all(valid_plots)) {
    stop("All elements in Plots must be ggplot objects.")
  }

  # Infer layout

  nplots <- length(Plots)

  if (AutoLayout &&
      is.null(ncol) &&
      is.null(nrow)) {

    if (nplots <= 2) {

      ncol <- nplots

    } else if (nplots <= 4) {

      ncol <- 2

    } else if (nplots <= 9) {

      ncol <- 3

    } else {

      ncol <- ceiling(sqrt(nplots))
    }

    nrow <- ceiling(nplots / ncol)
  }

  if (!is.null(ncol) && is.null(nrow)) {
    nrow <- ceiling(nplots / ncol)
  }

  if (!is.null(nrow) && is.null(ncol)) {
    ncol <- ceiling(nplots / nrow)
  }

  # Apply names as titles

  if (UseNamesAsTitles &&
      !is.null(names(Plots))) {

    for (i in seq_along(Plots)) {

      current_title <- Plots[[i]]$labels$title

      if (is.null(current_title) ||
          identical(current_title, "")) {

        if (!is.null(names(Plots)[i]) &&
            names(Plots)[i] != "") {

          Plots[[i]] <- Plots[[i]] +
            ggplot2::ggtitle(names(Plots)[i])
        }
      }
    }
  }

  # Remove titles

  if (RemoveTitles) {

    Plots <- lapply(
      Plots,
      function(p) {

        p +
          ggplot2::theme(
            plot.title = ggplot2::element_blank()
          )
      }
    )
  }

  # Apply base theme

  if (!is.null(Theme)) {

    base_theme <- Theme +
      ggplot2::theme(
        text = ggplot2::element_text(
          size = BaseFontSize
        )
      )

    Plots <- lapply(
      Plots,
      function(p) {
        p + base_theme
      }
    )
  }

  # Apply additional global theme

  if (!is.null(GlobalTheme)) {

    Plots <- lapply(
      Plots,
      function(p) {
        p + GlobalTheme
      }
    )
  }

  # Apply global layers/scales

  if (!is.null(GlobalLayers)) {

    for (layer in GlobalLayers) {

      Plots <- lapply(
        Plots,
        function(p) {
          p + layer
        }
      )
    }
  }

  shared <- NULL
  if (!identical(CommonLimits, FALSE) && !is.null(CommonLimits)) {
    shared <- ApplyCommonLimits(Plots, CommonLimits)
    Plots <- shared$Plots
  }

  # Extract shared legend

  legend <- NULL

  if (CollectLegend &&
      LegendPosition != "none") {

    legend_plot <- Plots[[1]] +
      ggplot2::theme(
        legend.position = LegendPosition,
        legend.box = ifelse(
          LegendPosition %in% c("top", "bottom"),
          "horizontal",
          "vertical"
        )
      )

    legend <- cowplot::get_legend(legend_plot)

    # Remove legends from individual plots

    Plots <- lapply(
      Plots,
      function(p) {
        p +
          ggplot2::theme(
            legend.position = "none"
          )
      }
    )
  }

  # Build plot grid

  plot_grid <- cowplot::plot_grid(
    plotlist = Plots,
    ncol = ncol,
    nrow = nrow,
    align = Align,
    axis = Axis,
    labels = Labels,
    label_size = LabelSize
  )

  # Combine legend and plots

  final_plot <- plot_grid

  if (!is.null(legend)) {

    if (LegendPosition == "top") {

      final_plot <- cowplot::plot_grid(
        legend,
        plot_grid,
        ncol = 1,
        rel_heights = c(
          LegendRelativeSize,
          1
        )
      )

    } else if (LegendPosition == "bottom") {

      final_plot <- cowplot::plot_grid(
        plot_grid,
        legend,
        ncol = 1,
        rel_heights = c(
          1,
          LegendRelativeSize
        )
      )

    } else if (LegendPosition == "left") {

      final_plot <- cowplot::plot_grid(
        legend,
        plot_grid,
        nrow = 1,
        rel_widths = c(
          LegendRelativeSize,
          1
        )
      )

    } else if (LegendPosition == "right") {

      final_plot <- cowplot::plot_grid(
        plot_grid,
        legend,
        nrow = 1,
        rel_widths = c(
          1,
          LegendRelativeSize
        )
      )
    }
  }

  if (all(vapply(Plots, inherits, logical(1), "ggplot"))) {
    attr(final_plot, "scidr_panels") <- list(plots = Plots, rows = nrow)
  }

  # Estimate dimensions

  SuggestedWidth <- ncol * SuggestedBaseWidth
  SuggestedHeight <- nrow * SuggestedBaseHeight

  if (LegendPosition %in% c("top", "bottom")) {
    SuggestedHeight <- SuggestedHeight * 1.08
  }

  if (LegendPosition %in% c("left", "right")) {
    SuggestedWidth <- SuggestedWidth * 1.08
  }

  # Return result

  if (ReturnMetadata) {

    result <- list(
      Plot = final_plot,
      nrow = nrow,
      ncol = ncol,
      SuggestedWidth = SuggestedWidth,
      SuggestedHeight = SuggestedHeight,
      NumPlots = nplots
    )
    if (!is.null(shared)) result$CommonLimits <- shared$Limits
    return(result)

  } else {

    return(final_plot)
  }
}

ApplyCommonLimits <- function(Plots, CommonLimits) {
  automatic <- isTRUE(CommonLimits)
  if (automatic) CommonLimits <- "both"
  if (!is.character(CommonLimits) || !length(CommonLimits) ||
      !all(CommonLimits %in% c("x", "y", "both", "color", "colour", "fill", "size"))) {
    stop("CommonLimits must be TRUE, FALSE or a selection of x, y, both, color, fill and size.")
  }
  CommonLimits[CommonLimits == "colour"] <- "color"
  if ("both" %in% CommonLimits) {
    CommonLimits <- c("x", "y", setdiff(CommonLimits, "both"))
  }

  # Trained scales include computed layers, stacked bars and facet panels.
  built <- lapply(Plots, ggplot2::ggplot_build)
  limits <- list()
  for (key in unique(CommonLimits)) {
    axis <- key %in% c("x", "y")
    aesthetic <- if (key == "color") "colour" else key
    per_plot <- lapply(built, function(b) {
      if (axis) return(b$layout[[paste0("panel_scales_", key)]])
      scale <- b$plot$scales$get_scales(aesthetic)
      if (is.null(scale)) list() else list(scale)
    })
    scales <- do.call(c, unname(per_plot))
    if (!length(scales) || any(vapply(scales, function(s) s$is_discrete(), logical(1)))) {
      if (automatic) next
      stop("CommonLimits requires a continuous ", key, " scale.")
    }
    transforms <- vapply(scales, function(s) s$trans$name, character(1))
    if (length(unique(transforms)) != 1L) {
      stop("Use the same transformation for the ", key, " scale in all panels.")
    }

    # A user-specified range takes precedence only when all panels agree.
    fixed <- lapply(scales, function(s) if (!is.null(s$limits)) s$get_limits())
    if (axis) {
      zoom <- lapply(Plots, function(p) {
        if (!inherits(p$coordinates, "CoordCartesian") || inherits(p$coordinates, "CoordSf")) {
          stop("CommonLimits requires Cartesian coordinates.")
        }
        p$coordinates$limits[[key]]
      })
      if (any(lengths(zoom) > 0L)) {
        if (!all(vapply(zoom, identical, logical(1), zoom[[1]])) || anyNA(zoom[[1]])) {
          stop("Remove conflicting or partial coordinate limits for ", key, ".")
        }
        limits[[key]] <- zoom[[1]]
        next
      }
    }
    if (any(lengths(fixed) > 0L) && !all(vapply(fixed, identical, logical(1), fixed[[1]]))) {
      stop("Remove conflicting scale limits for ", key, " or set them in GlobalLayers.")
    }

    values <- unlist(lapply(scales, function(s) {
      if (!s$is_empty()) s$get_limits()
    }), use.names = FALSE)
    if (!any(is.finite(values))) next
    bounds <- range(values, finite = TRUE)
    raw <- scales[[1]]$trans$inverse(bounds)
    limits[[key]] <- sort(raw)

    for (i in seq_along(Plots)) {
      if (!length(per_plot[[i]])) next
      p <- Plots[[i]]
      if (axis) {
        # Zoom after computing statistics. Keep the original coordinate settings.
        zoom <- p$coordinates$limits
        zoom[[key]] <- raw
        p$coordinates <- do.call(ggplot2::ggproto, list(NULL, p$coordinates, limits = zoom))
      } else {
        # ggplot stores continuous scale limits in transformed units.
        scale <- per_plot[[i]][[1]]$clone()
        scale$limits <- bounds
        p <- suppressMessages(p + scale)
      }
      Plots[[i]] <- p
    }
  }
  list(Plots = Plots, Limits = limits)
}
