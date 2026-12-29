#' Inspect person-level SOM soft membership
#'
#' @description Compare the membership probabilities for each participant across
#' clusters. Similar probabilities in several clusters indicate an uncertain
#' assignment.
#'
#' @param object A fitted Pipeline_SOM_MClust model or its Cluster_Project result.
#' @param clusters Optional subset of at least two cluster numbers, in vertex
#'   order. NULL shows every cluster in numerical order. Subsets condition on
#'   their retained probability, shown by opacity; RemainingProbability records
#'   the omitted mass.
#' @param color_by Name of a person-level or input-data column to color points
#'   by. Default Cluster; numeric columns use a continuous SciDataReportR palette.
#'   "BoundaryRule" colours people by which rule flagged them: Clear, Margin,
#'   Entropy or Both (margin below and entropy above the saved cut-offs).
#' @param margin_thresholds Optional finite preview margin cut-offs in between zero and one.
#'   Curves default to 101 cut-offs from 0 to 0.5 and always include the saved
#'   setting and supplied values. The legacy grid also uses supplied previews.
#' @param entropy_thresholds Optional finite entropy preview cut-offs in between zero and one.
#'   Curves default to 0.4, 0.5, 0.6, 0.7, 0.8 and 0.9, plus the saved setting
#'   and an entropy-rule-off curve. The legacy grid retains its existing defaults.
#' @param shading rule (default) certifies fibre rules; none omits shading.
#'   Rule needs all clusters shown; a cluster subset is drawn without shading.
#' @param shading_n Maximum hit-and-run draws per unresolved fibre (default 500L).
#'   Stop when both clear and flagged witnesses are found; certified cells need
#'   no draws. Sampling never certifies absence of a flag or clear membership.
#' @param shading_bins Bins per polygon axis (default 150L).
#' @param seed Isolated fibre-sampling seed, default 23492L; caller RNG restored.
#' @return A list with the following elements:
#'   \item{plots}{Polygon, MarginEntropy, ThresholdCurves, and deprecated
#'     ThresholdGrid ggplots. ThresholdGrid remains available for one release.}
#'   \item{data}{people (mapped rows), polygon (PolygonX/Y, retained and
#'     RemainingProbability), vertices (Cluster, PolygonX/Y), shading (bin
#'     centres, BinX/BinY/Bin, Rule/Certified/WitnessFlagged/WitnessClear/SampleN and conservative
#'     MinimumMarginLower/MaximumEntropyUpper), threshold_curves, threshold_grid, and settings.
#'     BoundaryPct and all returned shares are 0-1; curves display percentages.
#'     Entropy is NA for the entropy-rule-off curve.}
#'   \item{excluded_n}{Number of unmapped input people excluded from the plots.}
#'   \item{notes}{Exclusion notes, including mapped people with zero probability
#'     in selected clusters, omitted from Polygon only; and unresolved rule-cell counts.}
#' @details SoftProb_* remain person-level blended probabilities under both
#'   soft and hard assignment. Every cluster is a vertex of a regular polygon;
#'   people are probability-weighted vertex averages. Two clusters form a line
#'   segment with no shading; three form an equilateral triangle.
#'   Rule mode enumerates every fibre vertex (supports of at most three).
#'   A softmax dual bounds maximum entropy; margin bounds include all possible
#'   vertex winners. Clear-margin fibre vertices are enumerated separately for
#'   each winner; concavity bounds their minimum entropy. For k>3 the bounds
#'   cover the entire rectangular bin, certifying Always/Never conservatively.
#'   Hit-and-run supplies witnesses, never a proof of absence. Depends includes
#'   unresolved bins (Certified FALSE), not just proven mixed fibres. This is
#'   finite-resolution certification, not an exact planar rule for k>3.
#'   Above six clusters, sufficient entropy/mass bounds replace exponential
#'   clear-margin enumeration; more cells may remain unresolved.
#'   Three-cluster point fibres are classified exactly at bin centres, with no
#'   Depends labels.
#'   MarginEntropy carries a plotly tooltip (use plotly::ggplotly(p, tooltip =
#'   "text")): ID, row, cluster, top two clusters with probabilities, margin,
#'   entropy and which rule flagged the person.
#'   Open circles always show the real Flag_BoundaryParticipant. Subset views
#'   condition coordinates on retained mass and show that mass with opacity.
#'   Polygon and scatter share right-hand person-colour scales. ThresholdCurves
#'   shows the percentage flagged by margin below OR entropy above each pair
#'   of cut-offs, with the current pair marked and labelled. The standard x
#'   range is 0-0.5; saved or requested values above 0.5 extend it. With no finite
#'   diagnostics shares are NA. Previewing does not modify the object or save files.
#' @section Scales and boundary sensitivity:
#' NoveltyP, NoveltyQ and numeric p-value-like column names use
#' [scale_color_pvalue()] with a compact right-hand bar and breaks at 1, 0.1,
#' 0.05, 0.01 and 0.001. Lower p-values are drawn last and points have a dark
#' outline. Other numeric colours retain the SciDataReportR
#' gradient. The polygon has no centre label. The deprecated ThresholdGrid shows
#' boundary percentage for every Margin/Entropy pair: boundary means margin
#' below the margin threshold or normalized entropy above the entropy threshold.
#' Tile colours span the observed finite boundary shares (including constant
#' shares); all-NA grids use a 0-1 fallback. Each cell prints its percentage and the current pair has an outlined border,
#' helping assess sensitivity to moving the two thresholds. BoundaryPct remains
#' a 0-1 share in returned data. Returned grid columns are Margin and Entropy;
#' settings uses Margin, Entropy and BoundaryShare.
#' @section Interactive visualization:
#' For a single returned ggplot named `p`, use `SciDataReportR::MakeInteractive(p)`
#' to inspect cluster scores, margin and entropy on the margin plot.
#' ggiraph preserves the boxed margin and entropy cutoffs that Plotly drops.
#' For direct Plotly conversion use `plotly::ggplotly(p, tooltip = "text")`.
#' @export
#' @seealso [SOM_PlotMap()],
#'   [SOM_PlotMap3D()]
SOM_PlotSoftMembership <- function(object, clusters = NULL, color_by = "Cluster",
    margin_thresholds = NULL, entropy_thresholds = NULL, shading_n = 500L,
    seed = 23492L, shading = c("rule", "none"), shading_bins = 150L) {
  shading <- match.arg(shading)
  .ClusterSeeds(seed)
  if (!is.numeric(shading_n) || length(shading_n) != 1L || !is.finite(shading_n) ||
      shading_n < 1 || shading_n != floor(shading_n) || shading_n > .Machine$integer.max) stop("shading_n must be a positive integer.")
  if (!is.numeric(shading_bins) || length(shading_bins) != 1L || !is.finite(shading_bins) ||
      shading_bins < 1L || shading_bins != floor(shading_bins)) stop("shading_bins must be a positive integer.")
  projected <- inherits(object, "Project_SOMClust")
  if (!projected && !inherits(object, "Pipeline_SOM_MClust")) {
    stop("object must be a fitted SOM + Mclust model or its projection result.", call. = FALSE)
  }
  df_People <- object$DataWithClusters
  columns <- grep("^SoftProb_[0-9]+$", names(df_People), value = TRUE)
  if (!length(columns)) stop("Person-level SoftProb_* columns are required.", call. = FALSE)
  numbers <- as.integer(sub("SoftProb_", "", columns, fixed = TRUE))
  ord <- order(numbers)
  numbers <- numbers[ord]
  columns <- columns[ord]
  mapped <- !is.na(df_People$SOM_Node)
  excluded_n <- sum(!mapped)
  notes <- if (excluded_n) paste(excluded_n, "unmapped people excluded.") else character()
  if (excluded_n) message(notes)
  settings <- object$Specification$projection
  margin <- settings$boundary_margin_threshold
  entropy <- settings$boundary_entropy_threshold
  if (is.null(margin)) margin <- object$ProjectionFit$policy$boundary_margin_threshold
  if (is.null(entropy)) entropy <- object$ProjectionFit$policy$boundary_entropy_threshold
  if (is.null(margin) || is.null(entropy)) stop("Saved boundary thresholds are required.")
  # Which rule flagged each person, so plots can separate margin from entropy
  margin_hit <- df_People$SoftMargin < margin
  entropy_hit <- df_People$SoftEntropy > entropy
  df_People$BoundaryRule <- factor(dplyr::case_when(
    margin_hit & entropy_hit ~ "Both", margin_hit ~ "Margin", entropy_hit ~ "Entropy",
    !is.na(margin_hit) & !is.na(entropy_hit) ~ "Clear"),
    levels = c("Clear", "Margin", "Entropy", "Both"))
  attr(df_People$BoundaryRule, "label") <- "Boundary rule"
  if (length(color_by) != 1L || !is.character(color_by) || is.na(color_by)) stop("color_by must name one column.")
  if (!color_by %in% names(df_People) && color_by %in% names(object$DataWithClusters)) {
    df_People[[color_by]] <- object$DataWithClusters[[color_by]][match(df_People$.row_id, object$DataWithClusters$.row_id)]
    attr(df_People[[color_by]], "label") <- attr(object$DataWithClusters[[color_by]], "label", exact = TRUE)
  }
  if (!color_by %in% names(df_People)) stop("color_by is not present in the person-level or input data: ", color_by)
  color_label <- attr(df_People[[color_by]], "label", exact = TRUE)
  if (is.null(color_label)) {
    label <- unname(object$Specification$variable_labels[color_by])
    color_label <- if (length(label) == 1L && !is.na(label)) label else color_by
  }
  df_People <- df_People[mapped, , drop = FALSE]
  df_People$PlotColour <- df_People[[color_by]]
  numeric_color <- is.numeric(df_People$PlotColour) && !is.factor(df_People$PlotColour) && color_by != "Cluster"
  if (!numeric_color) df_People$PlotColour <- factor(df_People$PlotColour)
  color_limits <- if (numeric_color) {
    values <- df_People$PlotColour[is.finite(df_People$PlotColour)]
    if (length(values)) range(values) else c(0, 1)
  } else levels(df_People$PlotColour)
  ColourScale <- function() {
    if (color_by == "BoundaryRule") return(ggplot2::scale_color_manual(name = color_label,
      values = c(Clear = "grey60", Margin = unname(SciDataPalette()["Gold"]),
        Entropy = unname(SciDataPalette()["Blue"]), Both = unname(SciDataPalette()["Plum"])),
      limits = levels(df_People$BoundaryRule), drop = FALSE))
    if (numeric_color && .ClusterPValueColumn(color_by)) scale_color_pvalue(name = color_label,
      breaks = c(1, .1, .05, .01, .001),
      # NoveltyP cut-offs named on the bar so orange reads as still Typical
      labels = if (color_by == "NoveltyP") c("1", "0.1", "0.05", "0.01 Unusual", "0.001 Outlier") else .format_pvalue_labels,
      guide = ggplot2::guide_colourbar(order = 1,
        barheight = grid::unit(35, "mm"), barwidth = grid::unit(4, "mm"))) else
    if (numeric_color) ggplot2::scale_color_gradientn(colors = unname(SciDataPalette()[c("Navy", "Gold", "Cranberry")]),
      name = color_label, limits = color_limits) else
      .SciDataColourScale(name = color_label, limits = color_limits, drop = FALSE)
  }
  if (is.null(clusters)) clusters <- numbers
  if (!is.numeric(clusters) || length(clusters) < 2L ||
      anyNA(clusters) || anyDuplicated(clusters) || any(!clusters %in% numbers)) {
    stop("clusters must contain at least two distinct available cluster numbers.")
  }
  coordinates <- if (length(clusters) <= 3L) {
    rbind(c(0, 0), c(1, 0), c(.5, sqrt(3) / 2))[seq_along(clusters), , drop = FALSE]
  } else {
    angle <- pi / 2 - 2 * pi * (seq_along(clusters) - 1) / length(clusters)
    cbind(.5 + .5 * cos(angle), .5 + .5 * sin(angle))
  }
  df_Vertices <- tibble::tibble(Cluster = clusters, PolygonX = coordinates[, 1], PolygonY = coordinates[, 2])
  probability <- as.matrix(df_People[, paste0("SoftProb_", clusters), drop = FALSE])
  mass <- rowSums(probability)
  df_Polygon <- df_People
  df_Polygon$RemainingProbability <- pmax(0, 1 - mass)
  df_Polygon$SelectedProbability <- mass
  df_People$RemainingProbability <- df_Polygon$RemainingProbability
  df_People$SelectedProbability <- mass
  df_Polygon$PolygonX <- df_Polygon$PolygonY <- rep(NA_real_, nrow(df_Polygon))
  use <- is.finite(mass) & mass > 0
  xy <- (probability[use, , drop = FALSE] / mass[use]) %*% coordinates
  df_Polygon$PolygonX[use] <- xy[, 1]
  df_Polygon$PolygonY[use] <- xy[, 2]
  if (any(!use)) notes <- c(notes, paste(sum(!use), "mapped people have zero or unavailable probability in the selected clusters; omitted from Polygon only."))
  df_Polygon <- df_Polygon[use, , drop = FALSE]
  df_PolygonPlot <- df_Polygon
  if (numeric_color && .ClusterPValueColumn(color_by)) {
    df_PolygonPlot <- df_PolygonPlot[order(df_PolygonPlot$PlotColour,
      decreasing = TRUE, na.last = FALSE), , drop = FALSE]
  }
  df_CornerLabels <- df_Vertices
  direction <- sweep(coordinates, 2, colMeans(coordinates), "-")
  direction <- direction / sqrt(rowSums(direction^2))
  df_CornerLabels$PolygonX <- coordinates[, 1] + .09 * direction[, 1]
  df_CornerLabels$PolygonY <- coordinates[, 2] + .09 * direction[, 2]
  df_CornerLabels$LabelHjust <- ifelse(direction[, 1] < -.1, 1,
    ifelse(direction[, 1] > .1, 0, .5))
  p_polygon <- ggplot2::ggplot(df_PolygonPlot, ggplot2::aes(x = .data$PolygonX, y = .data$PolygonY, color = .data$PlotColour)) +
    # Fill always carries the colour variable; shape alone carries the boundary
    # flag (circle = not boundary, triangle = boundary). A thin dark ring under
    # each point keeps pale fills visible on the shading.
    ggplot2::geom_point(data = df_PolygonPlot[!df_PolygonPlot$Flag_BoundaryParticipant %in% TRUE, , drop = FALSE],
      shape = 1, colour = "grey20", size = 2.6, stroke = .35, show.legend = FALSE) +
    ggplot2::geom_point(data = df_PolygonPlot[df_PolygonPlot$Flag_BoundaryParticipant %in% TRUE, , drop = FALSE],
      shape = 2, colour = "grey20", size = 2.9, stroke = .35, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(alpha = .data$SelectedProbability,
      shape = .data$Flag_BoundaryParticipant),
      size = 2.1, show.legend = c(colour = TRUE, shape = TRUE, alpha = TRUE)) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17),
      limits = c("FALSE", "TRUE"), drop = FALSE,
      labels = c(`FALSE` = "Not boundary", `TRUE` = "Boundary"), name = "Boundary flag",
      guide = ggplot2::guide_legend(order = 3, ncol = 1)) +
    ggplot2::geom_text(data = df_CornerLabels, ggplot2::aes(x = .data$PolygonX, y = .data$PolygonY, label = .data$Cluster),
      inherit.aes = FALSE, vjust = .5) +
    ColourScale() + ggplot2::coord_equal(xlim = c(-.55, 1.55), ylim = c(-.16, 1.16), clip = "off") +
    ggplot2::theme_bw() + ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
      legend.position = "right", legend.box = "vertical",
      legend.title = ggplot2::element_text(size = 9), legend.text = ggplot2::element_text(size = 8)) +
    ggplot2::scale_alpha_continuous(name = "Probability in shown clusters", limits = c(0, 1), range = c(.15, 1),
      guide = if (length(clusters) < length(numbers)) "legend" else "none")
  if (nrow(df_Vertices) > 1L) p_polygon <- p_polygon + ggplot2::geom_path(
    data = df_Vertices[c(seq_len(nrow(df_Vertices)), if (nrow(df_Vertices) >= 3L) 1L), ],
    ggplot2::aes(x = .data$PolygonX, y = .data$PolygonY), inherit.aes = FALSE, color = "grey50")
  if (shading == "rule" && length(clusters) != length(numbers)) {
    shading <- "none"
    notes <- c(notes, "Rule shading needs every cluster; the subset is drawn without shading.")
  }
  df_Shading <- if (shading == "rule") .MembershipRuleShading(coordinates, margin, entropy, shading_bins, shading_n, seed) else tibble::tibble()
  if (shading == "rule" && nrow(df_Shading) && any(!df_Shading$Certified)) notes <- c(notes,
    paste(sum(!df_Shading$Certified), "rule cells remain unresolved and are conservatively shown as depends; inspect data$shading$Certified."))
  if (nrow(df_Shading)) {
    mapping <- ggplot2::aes(x = .data$PolygonX, y = .data$PolygonY, fill = .data$Rule)
    shade <- ggplot2::geom_tile(data = df_Shading, mapping,
      width = 1 / shading_bins, height = 1 / shading_bins, inherit.aes = FALSE, show.legend = c(fill = TRUE, colour = FALSE, shape = FALSE, alpha = FALSE))
    # Clip boundary tiles to the polygon without clipping its outside labels.
    next_vertices <- coordinates[c(2:nrow(coordinates), 1L), , drop = FALSE]
    orientation <- sign(sum(coordinates[, 1] * next_vertices[, 2] - next_vertices[, 1] * coordinates[, 2]))
    masks <- dplyr::bind_rows(lapply(seq_len(nrow(coordinates)), function(j) {
      edge <- next_vertices[j, ] - coordinates[j, ]
      # Tiles poke at most one bin outside the polygon. Masks only cover that
      # band: with clip = "off" a larger mask paints over neighbouring
      # patchwork panels (a k = 3 triangle went blank beside another plot).
      reach <- 3 / shading_bins
      unit_edge <- edge / sqrt(sum(edge^2))
      outward <- orientation * c(edge[2], -edge[1]) / sqrt(sum(edge^2)) * reach
      first <- coordinates[j, ] - reach * unit_edge
      last <- next_vertices[j, ] + reach * unit_edge
      xy <- rbind(first, last, last + outward, first + outward)
      tibble::tibble(X = xy[, 1], Y = xy[, 2], Edge = j)
    }))
    mask <- ggplot2::geom_polygon(data = masks, ggplot2::aes(.data$X, .data$Y, group = .data$Edge),
      inherit.aes = FALSE, fill = "white", colour = NA, show.legend = FALSE)
    p_polygon$layers <- c(list(shade, mask), p_polygon$layers)
    p_polygon <- p_polygon + ggplot2::scale_fill_manual(
      values = c(`Always flagged` = "#9AA9BE", `Depends on hidden probabilities` = "#E5EAF0", `Never flagged` = "white"),
      name = "Boundary rule here", drop = TRUE,
      guide = ggplot2::guide_legend(order = 2, override.aes = list(shape = NA, colour = "grey70")))
  }
  corner_layer <- which(vapply(p_polygon$layers, function(layer) inherits(layer$geom, "GeomText"), logical(1)))[1]
  p_polygon$layers[[corner_layer]]$mapping$label <- ggplot2::aes(label = paste("100% Cluster", .data$Cluster))$label
  p_polygon$layers[[corner_layer]]$mapping$hjust <- ggplot2::aes(hjust = .data$LabelHjust)$hjust
  valid <- is.finite(df_People$SoftMargin) & is.finite(df_People$SoftEntropy)
  share <- if (any(valid)) mean(df_People$Flag_BoundaryParticipant[valid]) else NA_real_
  # Tooltip for plotly::ggplotly(): who the person is and why they sit here
  id_var <- object$id_var
  person_id <- if (length(id_var) == 1L && id_var %in% names(df_People)) as.character(df_People[[id_var]]) else
    rep(NA_character_, nrow(df_People))
  row_id <- if (".row_id" %in% names(df_People)) df_People$.row_id else seq_len(nrow(df_People))
  prob_all <- as.matrix(df_People[, columns, drop = FALSE])
  top_two <- matrix(NA_real_, nrow(prob_all), 4L)
  for (i in seq_len(nrow(prob_all))) {
    p <- prob_all[i, ]
    if (all(is.na(p))) next
    o <- order(p, decreasing = TRUE)[1:2]
    top_two[i, ] <- c(numbers[o[1]], p[o[1]], numbers[o[2]], p[o[2]])
  }
  df_People$HoverText <- paste0(
    "<b>ID: ", ScidrHoverEscape(person_id), "</b><br>Row: ", row_id,
    "<br>Cluster: ", df_People$Cluster,
    "<br>Top cluster ", top_two[, 1], ": ", sprintf("%.2f", top_two[, 2]),
    "<br>Second cluster ", top_two[, 3], ": ", sprintf("%.2f", top_two[, 4]),
    "<br>Margin (top - second): ", sprintf("%.2f", df_People$SoftMargin),
    paste0(" (flag if < ", margin, ")"),
    "<br>Entropy: ", sprintf("%.2f", df_People$SoftEntropy),
    paste0(" (flag if > ", entropy, ")"),
    "<br>Flagged by: ", ifelse(df_People$BoundaryRule == "Clear", "neither (clear)",
      as.character(df_People$BoundaryRule)))
  p_margin <- ggplot2::ggplot(df_People[valid, ], ggplot2::aes(x = .data$SoftMargin, y = .data$SoftEntropy,
      color = .data$PlotColour, text = .data$HoverText)) +
    ggplot2::geom_point() + ggplot2::geom_vline(xintercept = margin, linetype = "dashed") +
    ggplot2::geom_hline(yintercept = entropy, linetype = "dashed") + ColourScale() +
    ggplot2::annotate("label", x = margin, y = 1, label = sprintf("margin = %.2f", margin),
      hjust = if (margin > .5) 1.05 else -.05, vjust = 1.1, size = 3) +
    ggplot2::annotate("label", x = 1, y = entropy, label = sprintf("entropy = %.2f", entropy),
      hjust = 1.05, vjust = if (entropy > .9) 1.1 else -.1, size = 3) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "right", legend.box = "vertical") +
    ggplot2::labs(x = "Soft margin", y = "Normalized soft entropy",
      title = if (is.finite(share)) sprintf("Boundary: %.1f%%", 100 * share) else "Boundary: unavailable")
  df_Grid <- if (projected) object$ProjectionFit$boundary_threshold_grid else object$ModelFit$boundary_threshold_grid
  if (is.null(df_Grid)) df_Grid <- .SOMBoundaryTables(df_People, margin, entropy)$boundary_threshold_grid
  if ("margin" %in% names(df_Grid)) names(df_Grid)[names(df_Grid) == "margin"] <- "Margin"
  if ("entropy" %in% names(df_Grid)) names(df_Grid)[names(df_Grid) == "entropy"] <- "Entropy"
  PreviewValues <- function(values, name) {
    if (!is.numeric(values) || !length(values) || any(!is.finite(values)) || any(values < 0 | values > 1)) stop(name, " must be finite thresholds between zero and one.")
    unique(values)
  }
  if (!is.null(margin_thresholds) || !is.null(entropy_thresholds)) {
    margins <- if (is.null(margin_thresholds)) unique(df_Grid$Margin) else PreviewValues(margin_thresholds, "margin_thresholds")
    entropies <- if (is.null(entropy_thresholds)) unique(df_Grid$Entropy) else PreviewValues(entropy_thresholds, "entropy_thresholds")
    df_Grid <- tibble::as_tibble(expand.grid(Margin = margins, Entropy = entropies))
    if (!any(df_Grid$Margin == margin & df_Grid$Entropy == entropy)) df_Grid <- dplyr::bind_rows(df_Grid,
      tibble::tibble(Margin = margin, Entropy = entropy))
    df_Grid$BoundaryPct <- vapply(seq_len(nrow(df_Grid)), function(i) {
      if (!any(valid)) return(NA_real_)
      mean(df_People$SoftMargin[valid] < df_Grid$Margin[i] | df_People$SoftEntropy[valid] > df_Grid$Entropy[i])
    }, numeric(1))
  }
  df_Grid$Display <- ifelse(is.finite(df_Grid$BoundaryPct), sprintf("%.1f%%", 100 * df_Grid$BoundaryPct), "NA")
  grid_values <- df_Grid$BoundaryPct[is.finite(df_Grid$BoundaryPct)]
  grid_limits <- if (length(grid_values)) range(grid_values) else c(0, 1)
  p_grid <- ggplot2::ggplot(df_Grid, ggplot2::aes(x = .data$Margin, y = .data$Entropy, fill = .data$BoundaryPct)) +
    ggplot2::geom_tile() + ggplot2::geom_text(ggplot2::aes(label = .data$Display,
      colour = ggplot2::after_scale(.SciDataContrastText(.data$fill))), show.legend = FALSE) +
    ggplot2::geom_tile(data = data.frame(Margin = margin, Entropy = entropy), inherit.aes = FALSE,
      ggplot2::aes(x = .data$Margin, y = .data$Entropy), fill = NA, colour = "black", linewidth = 1.1,
      width = ggplot2::resolution(df_Grid$Margin, zero = FALSE),
      height = ggplot2::resolution(df_Grid$Entropy, zero = FALSE)) +
    ggplot2::scale_fill_gradientn(colors = unname(SciDataPalette()[c("Navy", "Gold", "Cranberry")]),
      limits = grid_limits, labels = function(x) paste0(round(100 * x), "%"), name = "Boundary") +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom") +
    ggplot2::labs(title = "Boundary sensitivity to thresholds",
      x = "Boundary if margin below \u2026", y = "Boundary if entropy above \u2026")
  curve_margins <- sort(unique(c(seq(0, .5, length.out = 101L), margin,
    if (!is.null(margin_thresholds)) PreviewValues(margin_thresholds, "margin_thresholds"))))
  curve_entropies <- c(entropy, if (is.null(entropy_thresholds)) seq(.4, .9, by = .1) else
    PreviewValues(entropy_thresholds, "entropy_thresholds"))
  # Keep the exact saved value when a generated decimal differs only by roundoff.
  entropy_labels <- vapply(curve_entropies, function(value) format(value, digits = 15, trim = TRUE), character(1))
  curve_entropies <- sort(curve_entropies[!duplicated(entropy_labels)])
  df_Curves <- .SOMThresholdCurveData(df_People, curve_margins, curve_entropies)
  df_Current <- data.frame(Margin = margin, BoundaryPct = share,
    Setting = sprintf("current: margin %g, entropy %g, %s flagged", margin, entropy,
      if (is.finite(share)) sprintf("%.1f%%", 100 * share) else "unavailable"))
  p_curves <- ggplot2::ggplot(df_Curves, ggplot2::aes(.data$Margin, 100 * .data$BoundaryPct,
    colour = .data$EntropyRule, group = .data$EntropyRule)) +
    ggplot2::geom_line(na.rm = TRUE) + .SciDataColourScale(name = "Entropy cut-off") +
    ggplot2::geom_point(data = df_Current, ggplot2::aes(.data$Margin, 100 * .data$BoundaryPct),
      inherit.aes = FALSE, colour = "black", size = 3, na.rm = TRUE) +
    ggplot2::geom_label(data = df_Current, ggplot2::aes(.data$Margin, 100 * .data$BoundaryPct, label = .data$Setting),
      inherit.aes = FALSE, hjust = if (margin <= max(curve_margins) / 2) 0 else 1,
      vjust = if (is.finite(share) && share > .8) 1.4 else -.5, size = 2.7, na.rm = TRUE) +
    ggplot2::scale_y_continuous(limits = c(0, 100), expand = ggplot2::expansion(mult = c(.03, .08))) +
    ggplot2::theme_bw() + ggplot2::labs(
      title = "Boundary sensitivity to membership cut-offs",
      x = "Soft margin cut-off", y = "People flagged as boundary (%)")
  list(plots = list(Polygon = p_polygon, MarginEntropy = p_margin,
      ThresholdCurves = p_curves, ThresholdGrid = p_grid),
    data = list(people = df_People, polygon = df_Polygon, vertices = df_Vertices,
      shading = df_Shading, threshold_curves = df_Curves,
      threshold_grid = df_Grid, settings = tibble::tibble(Margin = margin, Entropy = entropy, BoundaryShare = share)),
    excluded_n = excluded_n, notes = notes)
}

#' Boundary share across preview cut-offs, using complete diagnostics only
#' @param people Mapped person table with SoftMargin and SoftEntropy.
#' @param margins Finite margin cut-offs to evaluate.
#' @param entropies Finite entropy cut-offs; an entropy-off curve is added.
#' @return Tibble with Margin, Entropy (NA for off), EntropyRule and BoundaryPct
#'   (a 0-1 share); unavailable shares are NA.
#' @noRd
.SOMThresholdCurveData <- function(people, margins, entropies) {
  result <- tibble::as_tibble(expand.grid(Margin = margins, Entropy = c(entropies, NA_real_)))
  labels <- vapply(entropies, function(value) format(value, digits = 15, trim = TRUE), character(1))
  result$EntropyRule <- factor(ifelse(is.na(result$Entropy), "entropy rule off",
    labels[match(result$Entropy, entropies)]), levels = c(labels, "entropy rule off"))
  valid <- is.finite(people$SoftMargin) & is.finite(people$SoftEntropy)
  result$BoundaryPct <- vapply(seq_len(nrow(result)), function(i) {
    if (!any(valid)) return(NA_real_)
    mean(people$SoftMargin[valid] < result$Margin[i] |
      (!is.na(result$Entropy[i]) & people$SoftEntropy[valid] > result$Entropy[i]))
  }, numeric(1))
  result
}
