.FormatPValueStars <- function(p_values,
                                thresholds = ScidrStarTiersThree,
                                IncludeTrendSymbol = FALSE) {
  ScidrPValueStars(
    p_values,
    tiers = thresholds,
    ns_label = "",
    na_label = "",
    IncludeTrendSymbol = IncludeTrendSymbol
  )
}

# Keep ordering logic in one place so every matrix-style plot clusters the
# numbers represented by its tiles, rather than its display labels.
.OrderHeatmapAxes <- function(data,
                               row_id,
                               column_id,
                               value,
                               row_order = NULL,
                               column_order = NULL,
                               cluster_rows = FALSE,
                               cluster_columns = FALSE) {
  if (!is.data.frame(data)) stop("data must be a data frame.")
  required_columns <- c(row_id, column_id, value)
  if (!all(required_columns %in% names(data))) {
    stop("row_id, column_id, and value must name columns in data.")
  }
  if (!is.logical(cluster_rows) || length(cluster_rows) != 1 || is.na(cluster_rows)) {
    stop("cluster_rows must be TRUE or FALSE.")
  }
  if (!is.logical(cluster_columns) || length(cluster_columns) != 1 || is.na(cluster_columns)) {
    stop("cluster_columns must be TRUE or FALSE.")
  }

  row_ids <- as.character(data[[row_id]])
  column_ids <- as.character(data[[column_id]])
  if (is.null(row_order)) row_order <- unique(row_ids)
  if (is.null(column_order)) column_order <- unique(column_ids)
  row_order <- as.character(row_order)
  column_order <- as.character(column_order)
  row_order <- unique(c(row_order, setdiff(unique(row_ids), row_order)))
  column_order <- unique(c(column_order, setdiff(unique(column_ids), column_order)))

  score_matrix <- matrix(
    NA_real_, nrow = length(row_order), ncol = length(column_order),
    dimnames = list(row_order, column_order)
  )
  score_values <- suppressWarnings(as.numeric(data[[value]]))
  for (idx in seq_along(score_values)) {
    row_idx <- match(row_ids[idx], row_order)
    column_idx <- match(column_ids[idx], column_order)
    if (!is.na(row_idx) && !is.na(column_idx)) {
      score_matrix[row_idx, column_idx] <- score_values[idx]
    }
  }

  ImputeProfiles <- function(values) {
    values[!is.finite(values)] <- NA_real_
    overall_median <- stats::median(values, na.rm = TRUE)
    if (!is.finite(overall_median)) overall_median <- 0
    for (idx in seq_len(ncol(values))) {
      column_median <- stats::median(values[, idx], na.rm = TRUE)
      if (!is.finite(column_median)) column_median <- overall_median
      values[is.na(values[, idx]), idx] <- column_median
    }
    values
  }

  ClusterOrder <- function(ids, profiles) {
    if (length(ids) < 2L) return(ids)
    profiles <- ImputeProfiles(profiles)
    if (!all(is.finite(profiles))) return(ids)
    ids[stats::hclust(stats::dist(profiles))$order]
  }

  if (isTRUE(cluster_rows)) row_order <- ClusterOrder(row_order, score_matrix)
  if (isTRUE(cluster_columns)) {
    column_order <- ClusterOrder(column_order, t(score_matrix))
  }

  list(
    rows = row_order,
    columns = column_order,
    cluster_rows = cluster_rows,
    cluster_columns = cluster_columns
  )
}

# Resolve a display-only triangle for heatmaps representing the same variable
# set on both axes. Returned estimates remain untouched; only `PlotData` is
# filtered. A triangular display needs one shared ordering, including when the
# caller requests clustering, so each unordered pair appears exactly once.
.ResolveHeatmapTriangle <- function(data,
                                    row_id,
                                    column_id,
                                    value,
                                    row_order = NULL,
                                    column_order = NULL,
                                    cluster_rows = FALSE,
                                    cluster_columns = FALSE,
                                    triangle = c("full", "upper", "lower")) {
  triangle <- match.arg(triangle)

  axis_order <- .OrderHeatmapAxes(
    data = data,
    row_id = row_id,
    column_id = column_id,
    value = value,
    row_order = row_order,
    column_order = column_order,
    cluster_rows = cluster_rows,
    cluster_columns = cluster_columns
  )

  row_ids <- unique(as.character(data[[row_id]]))
  column_ids <- unique(as.character(data[[column_id]]))
  is_symmetric <-
    length(row_ids) == length(column_ids) &&
    setequal(row_ids, column_ids)

  triangle_applied <- "full"
  if (triangle != "full" && is_symmetric) {
    shared_order <- if (!is.null(row_order)) {
      unique(as.character(row_order))
    } else {
      row_ids
    }
    shared_order <- unique(c(shared_order, setdiff(row_ids, shared_order)))

    # A symmetric matrix has identical row/column profiles. Cluster once and
    # reuse that order for both axes so upper/lower has an unambiguous meaning.
    shared_axis_order <- .OrderHeatmapAxes(
      data = data,
      row_id = row_id,
      column_id = column_id,
      value = value,
      row_order = shared_order,
      column_order = shared_order,
      cluster_rows = isTRUE(cluster_rows) || isTRUE(cluster_columns),
      cluster_columns = FALSE
    )
    axis_order$rows <- shared_axis_order$rows
    axis_order$columns <- shared_axis_order$rows
    triangle_applied <- triangle
  }

  plot_data <- data
  if (triangle_applied != "full") {
    row_index <- match(as.character(plot_data[[row_id]]), axis_order$rows)
    column_index <- match(as.character(plot_data[[column_id]]), axis_order$columns)
    keep <- if (triangle_applied == "upper") {
      column_index > row_index
    } else {
      column_index < row_index
    }
    plot_data <- plot_data[keep, , drop = FALSE]
  }

  axis_order$triangle <- triangle
  axis_order$triangle_applied <- triangle_applied
  axis_order$is_symmetric <- is_symmetric

  list(
    PlotData = plot_data,
    AxisOrder = axis_order
  )
}

.ApplyTidyPAdjustment <- function(data,
                                  p_col,
                                  adjust_scope = c("per_group", "per_variable", "matrix", "none"),
                                  group_col = "Group",
                                  variable_col = "Variable",
                                  method = "fdr") {
  adjust_scope <- match.arg(adjust_scope)

  if (!is.data.frame(data)) {
    stop("data must be a data frame.")
  }
  if (!p_col %in% names(data)) {
    stop("p_col was not found in data: ", p_col)
  }

  p_values <- suppressWarnings(as.numeric(data[[p_col]]))

  if (identical(adjust_scope, "none") || identical(method, "none")) {
    return(p_values)
  }

  if (identical(adjust_scope, "matrix")) {
    return(ApplyFDRCorrection(p_values, fdr_scope = "matrix", method = method))
  }

  if (identical(adjust_scope, "per_group")) {
    if (!group_col %in% names(data)) {
      stop("group_col was not found in data: ", group_col)
    }
    return(ApplyFDRCorrection(
      p_values,
      fdr_scope = "per_outcome",
      outcome_ids = data[[group_col]],
      method = method
    ))
  }

  if (!variable_col %in% names(data)) {
    stop("variable_col was not found in data: ", variable_col)
  }

  ApplyFDRCorrection(
    p_values,
    fdr_scope = "per_outcome",
    outcome_ids = data[[variable_col]],
    method = method
  )
}

.BuildHeatmapSignificanceLabels <- function(data,
                                            raw_p_col = "PValue",
                                            adjusted_p_col = "AdjustedPValue",
                                            star_p = c("raw", "adjusted", "none"),
                                            adjusted_significance_threshold = 0.05,
                                            IncludeTrendSymbol = FALSE) {
  star_p <- match.arg(star_p)

  if (!raw_p_col %in% names(data)) {
    stop("raw_p_col was not found in data: ", raw_p_col)
  }
  if (!adjusted_p_col %in% names(data)) {
    stop("adjusted_p_col was not found in data: ", adjusted_p_col)
  }

  star_values <- switch(
    star_p,
    raw = data[[raw_p_col]],
    adjusted = data[[adjusted_p_col]],
    none = rep(NA_real_, nrow(data))
  )

  data$SignificanceLabel <- if (identical(star_p, "none")) {
    rep("", nrow(data))
  } else {
    .FormatPValueStars(
      star_values,
      IncludeTrendSymbol = IncludeTrendSymbol
    )
  }

  adjusted_p <- suppressWarnings(as.numeric(data[[adjusted_p_col]]))
  data$IsAdjustedSignificant <- is.finite(adjusted_p) &
    adjusted_p <= adjusted_significance_threshold

  data
}

.GetHeatmapColorScale <- function(low_color = "#52BCA3FF",
                                  mid_color = "white",
                                  high_color = "#E58606FF",
                                  fill_midpoint = 0,
                                  fill_limits = NULL,
                                  fill_oob = scales::squish,
                                  name = "Estimated mean difference") {
  ggplot2::scale_fill_gradient2(
    low = low_color,
    mid = mid_color,
    high = high_color,
    midpoint = fill_midpoint,
    limits = fill_limits,
    oob = fill_oob,
    na.value = "grey90",
    name = name
  )
}

.AddHeatmapSignificanceLayers <- function(plot,
                                          data,
                                          x_col,
                                          y_col,
                                          label_col = "SignificanceLabel",
                                          outline_col = "IsAdjustedSignificant",
                                          adjusted_outline = TRUE,
                                          adjusted_outline_color = "black",
                                          adjusted_outline_linewidth = 1.0,
                                          star_color = "black",
                                          star_size = 4) {
  if (!label_col %in% names(data)) {
    stop("label_col was not found in data: ", label_col)
  }
  if (!outline_col %in% names(data)) {
    stop("outline_col was not found in data: ", outline_col)
  }

  out <- plot

  if (isTRUE(adjusted_outline)) {
    outline_data <- data[data[[outline_col]] %in% TRUE, , drop = FALSE]
    if (nrow(outline_data) > 0) {
      out <- out +
        ggplot2::geom_tile(
          data = outline_data,
          ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]]),
          inherit.aes = FALSE,
          fill = NA,
          color = adjusted_outline_color,
          linewidth = adjusted_outline_linewidth
        )
    }
  }

  out +
    ggplot2::geom_text(
      data = data,
      ggplot2::aes(
        x = .data[[x_col]],
        y = .data[[y_col]],
        label = .data[[label_col]]
      ),
      inherit.aes = FALSE,
      color = star_color,
      size = star_size,
      na.rm = TRUE
    )
}

.BuildHeatmapCaption <- function(score_type, star_p, adjusted_outline, threshold,
                                 outline_threshold, rank_test, IncludeTrendSymbol) {
  score <- if (score_type == "MScore") "M-score" else "Z-score"
  paste(c(
    paste0("Fill shows group minus referent mean differences on the ", score, " scale."),
    if (rank_test) "P-values test ranks, while color shows the descriptive mean difference.",
    if (star_p != "none") paste0("Stars require p < ", threshold, " on the selected scale (** at 0.01, *** at 0.001)."),
    if (star_p != "none" && IncludeTrendSymbol) "A plus sign marks nonsignificant values above 0.05 through 0.10.",
    if (adjusted_outline) paste0("Outlines use the selected correction with cutoff ", outline_threshold, ".")
  ), collapse = " ")
}

.DescribePairwiseAdjustment <- function(adjust_scope, method) {
  method_label <- dplyr::case_when(
    identical(method, "none") ~ "No multiple-comparison correction",
    identical(method, "fdr") ~ "FDR correction",
    identical(method, "bonferroni") ~ "Bonferroni correction",
    identical(method, "holm") ~ "Holm correction",
    TRUE ~ paste0(method, " correction")
  )

  if (identical(method, "none") || identical(adjust_scope, "none")) {
    return("No multiple-comparison correction")
  }

  scope_label <- dplyr::case_when(
    identical(adjust_scope, "per_group") ~ "within each group-vs-referent contrast across variables",
    identical(adjust_scope, "per_variable") ~ "within each variable across group-vs-referent contrasts",
    identical(adjust_scope, "matrix") ~ "across all displayed cells",
    TRUE ~ adjust_scope
  )

  paste(method_label, scope_label)
}

.ComputeSymmetricFillLimits <- function(values, fallback = c(-1, 1)) {
  values <- suppressWarnings(as.numeric(values))
  max_abs <- suppressWarnings(max(abs(values[is.finite(values)]), na.rm = TRUE))

  if (!is.finite(max_abs) || max_abs <= 0) {
    return(fallback)
  }

  c(-max_abs, max_abs)
}

.SdrBacktick <- function(x) {
  ScidrQuoteFormulaNames(as.character(x))
}

.SdrFormula <- function(lhs, rhs_terms) {
  ScidrRegressionFormula(as.character(rhs_terms), outcome = lhs)
}

.SdrLabelOrName <- function(data, variable) {
  lab <- tryCatch(
    sjlabelled::get_label(data[[variable]]),
    error = function(e) NULL
  )

  if (is.null(lab) || length(lab) == 0 || is.na(lab) || !nzchar(lab)) {
    return(variable)
  }

  as.character(lab)
}

ComparisonHeatmapRows <- function(data, group_var, variables, Referent, covariates,
                                  parameters, Parametric, alternative, ancova_method,
                                  adjust_scope, p_adjust_method, return_models) {
  groups <- setdiff(levels(data[[group_var]]), Referent)
  if (!length(groups)) stop("No nonreferent group levels are available.")
  pairs <- lapply(groups, function(level) c(level, Referent))
  models <- list()
  warnings <- character()
  results <- purrr::map_dfr(variables, function(variable) {
    params <- parameters[match(variable, parameters$Variable), , drop = FALSE]
    center <- if (Parametric) params$Mean else params$Median
    scale <- if (Parametric) params$SD else params$MAD
    available <- is.finite(center) && is.finite(scale) && scale > 0
    # An undefined scale cannot produce a tile. Keep the requested rows,
    # but count no observations as fitted and exclude them from correction.
    if (!available) data[[variable]] <- rep(NA_real_, nrow(data))
    analysis <- ComparisonPairs(data, variable, group_var, covariates, pairs,
                                Parametric, alternative, ancova_method, return_models)
    rows <- analysis$Results
    if (!available) {
      rows$Reason <- "Referent SD or MAD is zero or unavailable"
      scale <- NA_real_
    }
    if (!is.null(analysis$Model)) models[[variable]] <<- analysis$Model
    failed <- rows$Status == "failed"
    if (any(failed)) {
      warnings <<- c(warnings, paste(variable, rows$Term[failed], rows$Reason[failed], sep = ": "))
    }
    rows$Variable <- variable
    rows$VariableLabel <- .SdrLabelOrName(data, variable)
    rows$TransformedVariable <- paste0(if (Parametric) ".PairwiseHeatmap_Z_" else ".PairwiseHeatmap_M_", variable)
    rows$ScoreType <- if (Parametric) "ZScore" else "MScore"
    rows$Group <- rows$GroupLabel <- rows$ComparisonLevel
    rows$Referent <- rows$ReferentLabel <- rows$ReferenceLevel
    rows$Contrast <- "Group - Referent"
    rows$NCompleteModel <- rows$N
    rows$ModelStatus <- ifelse(failed, "Failed", "OK")
    rows$Notes <- rows$Reason
    missing_groups <- setdiff(levels(data[[group_var]]), unique(c(
      rows$ComparisonLevel[rows$NGroup > 0], rows$ReferenceLevel[rows$NReferent > 0])))
    rows$DroppedGroupLevels <- if (length(missing_groups)) paste(missing_groups, collapse = ", ") else NA_character_
    rows$ModelFormulaInternal <- paste(deparse(.SdrFormula(variable, c(group_var, covariates))), collapse = " ")
    rows$ModelFormula <- paste(rows$VariableLabel, "~", paste(c(group_var, covariates), collapse = " + "))
    rows$AnalysisDifference <- rows$Estimate
    rows$EstimatedMarginalMean <- (rows$GroupMean - center) / scale
    rows$ReferentEstimatedMarginalMean <- (rows$ReferenceMean - center) / scale
    rows$EstimatedMeanDifference <- rows$Estimate <- rows$AnalysisDifference / scale
    rows$StandardError <- rows$StandardError / scale
    rows$ConfidenceIntervalLower <- rows$ConfLow <- rows$ConfLow / scale
    rows$ConfidenceIntervalUpper <- rows$ConfHigh <- rows$ConfHigh / scale
    rows
  })
  results$AdjustmentScope <- adjust_scope
  results$AdjustmentMethod <- p_adjust_method
  results$Adjustment <- .DescribePairwiseAdjustment(adjust_scope, p_adjust_method)
  results$AdjustedPValue <- .ApplyTidyPAdjustment(results, "PValue", adjust_scope, method = p_adjust_method)
  list(
    Results = results,
    Models = if (isTRUE(return_models)) models else NULL,
    Warnings = unique(warnings)
  )
}

# Tile edges separate cells on heatmaps. Point matrices need row and column guides.
ScidrMatrixTheme <- function(points = FALSE, bottom = FALSE) {
  ink <- "#20364B"
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.subtitle = ggplot2::element_text(size = 8.5, colour = "#475D70",
                                            margin = ggplot2::margin(b = 10)),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 9, colour = ink),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = if (points) {
        ggplot2::element_line(colour = "#E1E8EE", linewidth = 0.35)
      } else {
        ggplot2::element_blank()
      },
      legend.position = if (bottom) "bottom" else "right",
      legend.title = ggplot2::element_text(size = 9.5, face = "bold", colour = ink),
      legend.text = ggplot2::element_text(size = 8.5, colour = ink),
      plot.margin = ggplot2::margin(10, 12, 10, 10)
    )
}

ScidrMatrixSizes <- c("ns" = 2, "+" = 2.7, "*" = 3.5, "**" = 4, "***" = 6)

ScidrMatrixBands <- function(stars) {
  # Use a single diamond for both of the smallest p-value tiers.
  bands <- as.character(stars)
  bands[bands == "****"] <- "***"
  factor(bands, levels = names(ScidrMatrixSizes))
}

ScidrMatrixSymbols <- function(IncludeTrendSymbol, Pthresh) {
  shapes <- c("ns" = 16, "+" = 3, "*" = 17, "**" = 15, "***" = 18)
  bands <- names(shapes)
  if (!IncludeTrendSymbol) bands <- setdiff(bands, "+")
  labels <- c(
    "ns" = if (IncludeTrendSymbol) "ns (p = 0.05 or p > 0.10)" else "ns (p >= 0.05)",
    "+" = "+ (0.05 < p <= 0.10)",
    "*" = "* (0.01 < p < 0.05)",
    "**" = "** (0.001 < p <= 0.01)",
    "***" = "*** (p <= 0.001)"
  )
  if (Pthresh != 0.05) {
    labels["ns"] <- "Not significant"
    labels["*"] <- paste0("* (p < ", Pthresh, ")")
  }
  list(
    ggplot2::scale_shape_manual(
      values = shapes, labels = labels[bands], name = "Significance",
      limits = bands, breaks = bands, drop = FALSE,
      guide = ggplot2::guide_legend(order = 1, override.aes = list(
        size = unname(ScidrMatrixSizes[bands]), colour = "#20364B", stroke = 1))),
    ggplot2::scale_size_manual(values = ScidrMatrixSizes, limits = bands,
                               drop = FALSE, guide = "none")
  )
}

ScidrMatrixEffectScale <- function() {
  ggplot2::scale_colour_gradientn(
    colours = c("#98ADBD", "#368EAE", "#155485", "#101E56"),
    limits = c(0, 1), transform = "sqrt", oob = scales::squish,
    breaks = c(0, 0.25, 0.5, 0.75, 1), na.value = "grey70",
    name = "Effect Size", guide = ggplot2::guide_colourbar(order = 2)
  )
}
