#' Make a pairwise referent heatmap
#'
#' Compare each group with a named referent for continuous outcomes. Positive
#' values mean the comparison group has a higher mean. Color shows the difference
#' in referent SD or MAD units. Tests use the original analysis scale.
#'
#' @inheritParams MakeComparisonTable
#' @param data A data frame.
#' @param group_var Character scalar naming the grouping variable.
#' @param variables Character vector of continuous outcome variables.
#'   Ordered factors selected here use level ranks (1, 2, 3, ...).
#' @param Referent Character scalar naming the referent level of `group_var`.
#' @param covariates Optional character vector of covariates.
#' @param Parametric Use Welch tests and Z-score colors when TRUE, or
#' Wilcoxon rank-sum tests and M-score colors when FALSE. With covariates
#' this selects only the color scale. Use `ancova_method` for inference.
#' @param alternative For two groups, `"greater"` tests the second factor
#' level against the first regardless of which group is displayed as the
#' referent. With more groups, contrasts remain two-sided.
#' @param show_caption Logical; add an explanatory caption to the plot.
#' @param x_axis_text_angle Numeric angle for x-axis labels. Defaults to `0`.
#' @param adjust_scope Multiple-comparison correction scope. `"per_group"`
#'   adjusts across variables within each group-vs-referent contrast;
#'   `"per_variable"` adjusts across group contrasts within each variable;
#'   `"matrix"` adjusts across all displayed cells; `"none"` applies no
#'   correction.
#' @param adjust_method Method passed to \ifelse{latex}{\code{stats::p.adjust()}}{\code{\link[stats:p.adjust]{stats::p.adjust()}}}. The default `"none"`
#'   leaves p-values uncorrected. Scope alone does not enable correction.
#' @param star_p By default, stars use `AdjustedPValue`. With `adjust_method =
#'   "none"` this equals the raw p-value. For BH across biomarkers within each
#'   group comparison, set `adjust_method = "fdr"` and `adjust_scope =
#'   "per_group"`. Use `star_p = "none"` to hide stars.
#' @param adjusted_outline Logical; outline cells significant after adjustment.
#' @param adjusted_significance_threshold Threshold for adjusted-significant
#'   outlines. Defaults to `Pthresh` unless set separately.
#' @param adjusted_outline_color,adjusted_outline_linewidth Appearance of the
#'   adjusted-significant outline.
#' @param low_color,mid_color,high_color Diverging heatmap colors.
#' @param fill_midpoint Numeric midpoint for the fill scale.
#' @param fill_limits Optional numeric vector of length 2. If `NULL`, symmetric
#'   limits are computed from the observed estimated mean differences.
#' @param fill_oob Out-of-bounds handler for the fill scale.
#' @param cluster_rows,cluster_columns Logical; optionally cluster rows or
#'   columns based on estimated mean differences.
#' @param return_models Include analysis-scale linear models for adjusted
#' comparisons. Unadjusted two-sample tests do not fit a linear model.
#' @param star_color,star_size Appearance of p-value stars.
#' @param IncludeTrendSymbol Logical; add a plus sign for `0.05 < p <= 0.10`.
#'
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' For supported tile layers, ggiraph keeps labels aligned with cells. Other layouts use Plotly.
#'
#' @return Use `$Plot` for the heatmap and `$Results` for individual contrasts.
#' `AnalysisDifference` is in analysis units and `Estimate` is in referent units.
#' Check `$ScalingParameters`, `$Diagnostics` when enabled, and `$Warnings` for
#' unavailable cells. The object also includes `$Settings`, `$AxisOrder`, `$Models`
#' and `$Metadata`.
#'
#' @details
#' Each contrast is comparison group minus referent. Without covariates,
#' only those two groups contribute observations. Adjusted comparisons use
#' a common complete-case model per outcome across groups. The default HC3
#' tests use approximate Satterthwaite degrees of freedom.
#'
#' `AnalysisDifference` is the mean difference on the analysis scale.
#' `Estimate`, `EstimatedMeanDifference`, standard errors and two-sided 95%
#' intervals use the referent scale. For rank tests the displayed difference
#' is descriptive and no mean-difference standard error or interval is given.
#' Scaling uses observed referent values before covariate filtering. A zero
#' or unavailable scale produces failed cells with zero fitted observations.
#'
#' By default stars use raw p-values and `AdjustedPValue` equals `PValue`.
#' Set `adjust_method = "bonferroni"` to match the default table correction
#' within each outcome. `PValueFDR`
#' always gives BH within the requested scope (matrix if scope is none).
#' For the previous correction and annotation settings use
#' `adjust_scope = "per_group", adjust_method = "fdr", star_p = "raw"`.
#'
#' @section Comparing groups:
#' Each column compares one group with the referent. `cluster_rows` changes
#' the order of the variables. To compare results with [MakeComparisonTable()],
#' use the same outcomes, reference group, covariates, analysis scale, test
#' and adjustment method. Set `adjust_scope = "per_variable"` to adjust within
#' each outcome.
#'
#' @references
#' Adjusted contrasts use `emmeans`. Robust standard errors use
#' `sandwich::vcovHC()`.
#'
#' Lenth R, Piaskowski J (2026). emmeans: Estimated Marginal Means, aka
#' Least-Squares Means. R package version 2.0.3.
#' \doi{10.32614/CRAN.package.emmeans}
#'
#' Zeileis A (2004). Econometric Computing with HC and HAC Covariance Matrix
#' Estimators. Journal of Statistical Software, 11(10), 1-17.
#' \doi{10.18637/jss.v011.i10}
#'
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' # Only two participants have E2E2.
#' df_Genotypes <- subset(df_All, Genotype != "E2E2")
#' vars_Biomarkers <- c("Apolipoprotein_E", "Ab_42", "tau", "p_tau")
#' res <- MakePairwiseHeatmap(
#'   df_Genotypes, group_var = "Genotype", variables = vars_Biomarkers,
#'   Referent = "E3E3", adjust_method = "fdr", adjust_scope = "matrix"
#' )
#' res$Plot
#' head(res$Results)
#'
#' @details
#' Categorical input safeguards apply to `group_var`.
#' Numeric columns are converted locally to factors, with a warning, only when
#' all observed values are finite whole-number codes and there are at most 10
#' distinct non-missing values. Other numeric inputs error: explicitly convert
#' the column to a factor first if categorical treatment is intended (for
#' example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values alone
#' do not establish categorical meaning. Factors, character columns, and logical
#' columns are accepted; more than 10 observed categories warn and continue.
#' Entirely missing columns produce unavailable statistical requests; unsupported types error. Caller data are unchanged,
#' and existing restrictions on the required number of groups still apply.
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#'
#' @section Reading the plot:
#' * **Rows** show measurements.
#' * **Columns** show groups compared with `Referent`.
#' * **Color** shows the signed difference on the reference group scale.
#' * **Shape and size** are fixed for the tiles. Read the significance symbols
#'   separately from the direction of the difference.
#' * **Missing cells**. A contrast requires data from both groups and a usable
#'   reference scale.
#' @seealso [ApplyFDRCorrection()],
#'   [MakeComparisonTable()],
#'   [PlotPairwiseMiningMatrix()],
#'   [PlotMiningMatrix()]
#' @param p_adjust_method Deprecated. Use `adjust_method`.
MakePairwiseHeatmap <- function(data,
                                group_var,
                                variables,
                                Referent,
                                covariates = NULL,
                                Parametric = TRUE,
                                alternative = c("two.sided", "greater", "less"),
                                adjust_scope = c("per_variable", "per_group", "matrix", "none"),
                                adjust_method = c("none", "bonferroni", "fdr", "holm"),
                                star_p = c("adjusted", "raw", "none"),
                                adjusted_outline = FALSE,
                                adjusted_significance_threshold = 0.05,
                                adjusted_outline_color = "black",
                                adjusted_outline_linewidth = 1.0,
                                low_color = "#52BCA3FF",
                                mid_color = "white",
                                high_color = "#E58606FF",
                                fill_midpoint = 0,
                                fill_limits = NULL,
                                fill_oob = scales::squish,
                                cluster_rows = FALSE,
                                cluster_columns = FALSE,
                                show_caption = FALSE,
                                x_axis_text_angle = 0,
                                return_models = FALSE,
                                star_color = "black",
                                star_size = 4,
                                IncludeTrendSymbol = FALSE,
    Pthresh = 0.05,
    PVar = "PValue",
    ancova_method = c("HC3", "classical", "HC3_residual"),
    diagnostics = TRUE,
    log_vars = NULL,
    id_var = NULL,
    continuous_vars = NULL,
    p_adjust_method = lifecycle::deprecated()) {
  if (!missing(p_adjust_method)) {
    if (!missing(adjust_method)) stop("Supply only one of adjust_method and p_adjust_method.")
    lifecycle::deprecate_warn("23.0.0", "MakePairwiseHeatmap(p_adjust_method)", "MakePairwiseHeatmap(adjust_method)")
    adjust_method <- p_adjust_method
  }
  .scidr_inference <- ScidrStartInference("MakePairwiseHeatmap", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  ancova_method <- match.arg(ancova_method)
  if (missing(adjusted_significance_threshold)) adjusted_significance_threshold <- Pthresh
  if (!is.numeric(adjusted_significance_threshold) || length(adjusted_significance_threshold) != 1 ||
      !is.finite(adjusted_significance_threshold) || adjusted_significance_threshold <= 0 ||
      adjusted_significance_threshold >= 1) stop("Invalid adjusted_significance_threshold.")
  if (!is.logical(diagnostics) || length(diagnostics) != 1 || is.na(diagnostics)) stop("diagnostics must be TRUE or FALSE.")
  adjust_scope <- match.arg(adjust_scope)
  adjust_method <- match.arg(adjust_method)
  star_p <- match.arg(star_p)
  if (star_p != "none" && ("PVar" %in% names(.scidr_inference$Call) || !is.null(.scidr_inference$Parent))) star_p <- if (PVar == "PValue") "raw" else "adjusted"
  if (!"PVar" %in% names(.scidr_inference$Call) && is.null(.scidr_inference$Parent) && star_p == "adjusted") .scidr_inference$PVar <- "AdjustedPValue"
  alternative <- match.arg(alternative)

  if (!is.data.frame(data)) {
    stop("data must be a data frame.")
  }
  if (!is.character(group_var) || length(group_var) != 1) {
    stop("group_var must be a single character string.")
  }
  if (!group_var %in% names(data)) {
    stop("group_var was not found in data: ", group_var)
  }
  data <- ScidrPrepareCategorical(data, group_var, "group_var")
  if (!is.character(variables) || length(variables) == 0) {
    stop("variables must be a non-empty character vector.")
  }
  if (!all(variables %in% names(data))) {
    stop(
      "Variable(s) not found: ",
      paste(setdiff(variables, names(data)), collapse = ", ")
    )
  }
  if (missing(Referent) || is.null(Referent) || !is.character(Referent) || length(Referent) != 1) {
    stop("Referent must be supplied as a single character level name.")
  }
  if (!is.logical(Parametric) || length(Parametric) != 1 || is.na(Parametric)) {
    stop("Parametric must be TRUE or FALSE.")
  }
  if (!is.logical(cluster_rows) || length(cluster_rows) != 1 || is.na(cluster_rows)) {
    stop("cluster_rows must be TRUE or FALSE.")
  }
  if (!is.logical(cluster_columns) || length(cluster_columns) != 1 || is.na(cluster_columns)) {
    stop("cluster_columns must be TRUE or FALSE.")
  }
  if (!is.logical(show_caption) || length(show_caption) != 1 || is.na(show_caption)) {
    stop("show_caption must be TRUE or FALSE.")
  }
  if (!is.numeric(x_axis_text_angle) || length(x_axis_text_angle) != 1 || !is.finite(x_axis_text_angle)) {
    stop("x_axis_text_angle must be a single finite numeric value.")
  }
  if (!is.null(covariates) && !all(covariates %in% names(data))) {
    stop(
      "Covariate(s) not found: ",
      paste(setdiff(covariates, names(data)), collapse = ", ")
    )
  }
  if (!is.null(fill_limits)) {
    if (!is.numeric(fill_limits) || length(fill_limits) != 2 || any(!is.finite(fill_limits))) {
      stop("fill_limits must be NULL or a finite numeric vector of length 2.")
    }
    if (fill_limits[[1]] >= fill_limits[[2]]) {
      stop("fill_limits must be ordered from low to high.")
    }
  }

  variables <- unique(variables)
  score_type <- if (isTRUE(Parametric)) "ZScore" else "MScore"
  covariates <- if (length(covariates)) unique(covariates) else NULL
  if (group_var %in% c(variables, covariates) || any(variables %in% covariates)) stop("Outcomes, group and covariates must be distinct.")
  ComparisonCheckIDs(data, id_var)
  data <- .ScoreOrdinals(data, variables)
  data <- ComparisonLogData(data, variables, log_vars, TRUE, continuous_vars)

  numeric_ok <- vapply(data[variables], is.numeric, logical(1))
  if (!all(numeric_ok)) {
    stop(
      "MakePairwiseHeatmap currently requires continuous numeric variables. Non-numeric: ",
      paste(variables[!numeric_ok], collapse = ", ")
    )
  }

  if (!all(continuous_vars %in% variables)) stop("continuous_vars must name requested outcomes.")
  binary <- variables[vapply(data[variables], function(x) length(unique(x[!is.na(x)])) == 2L, logical(1))]
  ambiguous <- setdiff(binary, continuous_vars)
  if (length(ambiguous)) {
    stop("Two-valued outcomes are categorical by default. Use continuous_vars only for continuous measurements: ",
         paste(ambiguous, collapse = ", "))
  }
  group_for_scaling <- if (is.factor(data[[group_var]])) {
    droplevels(data[[group_var]])
  } else if (is.logical(data[[group_var]])) {
    factor(data[[group_var]], levels = c(FALSE, TRUE))
  } else {
    factor(data[[group_var]])
  }

  if (!length(stats::na.omit(group_for_scaling))) return(ScidrFailRequestedInference("MakePairwiseHeatmap",
    "Grouping variable has no observed non-missing levels.", group_var))
  if (!Referent %in% levels(group_for_scaling)) {
    stop("Referent level not found: ", Referent)
  }
  if (!identical(alternative, "two.sided") && nlevels(group_for_scaling) != 2) {
    warning("`alternative` is only available for two-group comparisons; retaining existing two-sided referent contrasts.", call. = FALSE)
  }
  group_for_scaling <- droplevels(group_for_scaling)
  if (nlevels(group_for_scaling) != 2) alternative <- "two.sided"
  data[[group_var]] <- group_for_scaling

  referent_data <- data[group_for_scaling == Referent & !is.na(group_for_scaling), , drop = FALSE]
  if (nrow(referent_data) < 2) {
    return(ScidrFailRequestedInference("MakePairwiseHeatmap",
      "At least two referent rows are required to estimate scaling parameters.", group_var))
  }

  Scale <- if (Parametric) ZScore_CreateObject else MScore_CreateObject
  scale_obj <- Scale(data = referent_data, variables = variables,
                     RetainLabels = FALSE, RenameLabels = FALSE)
  contrast_res <- ComparisonHeatmapRows(
    data, group_var, variables, Referent, covariates, scale_obj$Parameters,
    Parametric, alternative, ancova_method, adjust_scope, adjust_method, return_models
  )
  results <- ScidrPairwiseDisplay(contrast_res$Results, adjust_scope, star_p, IncludeTrendSymbol)
  outline_p <- if (PVar == "PValueFDR") results$PValueFDR else results$AdjustedPValue
  results$IsAdjustedSignificant <- is.finite(outline_p) & outline_p < adjusted_significance_threshold
  if (diagnostics) {
    df_Diagnostics <- purrr::map_dfr(variables, function(variable) {
      ComparisonDiagnostics(data, variable, group_var, covariates, TRUE)
    })
    results$Flags <- df_Diagnostics$Flags[match(results$Variable, df_Diagnostics$Outcome)]
  }

  if (!nrow(results)) {
    empty_plot <- ggplot2::ggplot() +
      ggplot2::geom_blank() +
      ggplot2::theme_bw() +
      ggplot2::labs(
        subtitle = "No pairwise referent contrasts were available."
      )

    out <- list(
      Plot = empty_plot,
      Results = results,
      Models = contrast_res$Models,
      Settings = list(),
      ScalingParameters = scale_obj$Parameters,
      Warnings = contrast_res$Warnings
    )
    class(out) <- c("SciDataReportRPairwiseHeatmap", class(out))
    return(out)
  }

  group_levels <- levels(group_for_scaling)
  group_order <- setdiff(group_levels, Referent)
  row_order <- variables

  AxisOrder <- .OrderHeatmapAxes(
    results, row_id = "Variable", column_id = "Group",
    value = "EstimatedMeanDifference", row_order = row_order,
    column_order = group_order, cluster_rows = cluster_rows,
    cluster_columns = cluster_columns
  )
  row_order <- AxisOrder$rows
  group_order <- AxisOrder$columns

  row_labels <- stats::setNames(
    vapply(row_order, function(v) .SdrLabelOrName(data, v), character(1)),
    row_order
  )

  row_labels[] <- make.unique(unname(row_labels))
  results$RowLabel <- row_labels[results$Variable]
  results$ColumnLabel <- results$GroupLabel
  results$RowLabel <- factor(results$RowLabel, levels = rev(row_labels))
  results$ColumnLabel <- factor(results$ColumnLabel, levels = group_order)

  fill_limits_used <- if (is.null(fill_limits)) {
    .ComputeSymmetricFillLimits(results$EstimatedMeanDifference)
  } else {
    fill_limits
  }

  caption <- if (isTRUE(show_caption)) {
    .BuildHeatmapCaption(
      score_type = score_type,
      star_p = star_p,
      adjusted_outline = adjusted_outline,
      threshold = Pthresh, outline_threshold = adjusted_significance_threshold,
      rank_test = !Parametric && is.null(covariates),
      IncludeTrendSymbol = IncludeTrendSymbol
    )
  } else {
    NULL
  }

  plot <- ggplot2::ggplot(
    results,
    ggplot2::aes(
      x = .data$ColumnLabel,
      y = .data$RowLabel,
      fill = .data$EstimatedMeanDifference,
      text = FormatPlotTooltip(Outcome = .data$RowLabel,
        Group = .data$ColumnLabel,
        `Mean difference` = .data$EstimatedMeanDifference,
        p = .data$PValue,
        `Adjusted p` = .data$AdjustedPValue)
    )
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.25) +
    .GetHeatmapColorScale(
      low_color = low_color,
      mid_color = mid_color,
      high_color = high_color,
      fill_midpoint = fill_midpoint,
      fill_limits = fill_limits_used,
      fill_oob = fill_oob,
      name = paste0("Referent-scaled\n", ifelse(score_type == "ZScore", "Z-score", "M-score"))
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 7, color = "grey40"),
      axis.title = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(
        angle = x_axis_text_angle,
        hjust = if (x_axis_text_angle == 0) 0.5 else 1,
        vjust = if (x_axis_text_angle == 0) 0.5 else 1
      ),
      panel.grid = ggplot2::element_blank()
    ) +
    ggplot2::labs(caption = caption, subtitle = switch(star_p,
        none = "Significance stars hidden",
        raw = "Significance: raw p-values (no multiple-comparison correction)",
        adjusted = if (.scidr_inference$PVar != "AdjustedPValue") ScidrAdjustedSignificanceSubtitle(if (adjust_scope == "none") "matrix" else adjust_scope) else
          if (adjust_scope == "none" || adjust_method == "none") "Significance: raw p-values (no multiple-comparison correction)" else
          if (adjust_method == "fdr") ScidrAdjustedSignificanceSubtitle(adjust_scope) else
          ScidrAdjustedSignificanceSubtitle(adjust_scope, method = adjust_method)))

  plot <- .AddHeatmapSignificanceLayers(
    plot = plot,
    data = results,
    x_col = "ColumnLabel",
    y_col = "RowLabel",
    label_col = "SignificanceLabel",
    outline_col = "IsAdjustedSignificant",
    adjusted_outline = adjusted_outline,
    adjusted_outline_color = adjusted_outline_color,
    adjusted_outline_linewidth = adjusted_outline_linewidth,
    star_color = star_color,
    star_size = star_size
  )

  settings <- list(
    group_var = group_var,
    variables = variables,
    Referent = Referent,
    covariates = covariates,
    Parametric = Parametric,
    alternative = alternative,
    ancova_method = ancova_method,
    log_vars = log_vars,
    ScoreType = score_type,
    ScalingReference = "Referent",
    adjust_scope = adjust_scope,
    p_adjust_method = adjust_method,
    star_p = star_p,
    PVar = .scidr_inference$PVar,
    Pthresh = Pthresh,
    adjusted_outline = adjusted_outline,
    adjusted_significance_threshold = adjusted_significance_threshold,
    IncludeTrendSymbol = IncludeTrendSymbol,
    fill_limits = fill_limits,
    fill_limits_used = fill_limits_used,
    fill_midpoint = fill_midpoint,
    colors = c(
      low_color = low_color,
      mid_color = mid_color,
      high_color = high_color
    ),
    cluster_rows = cluster_rows,
    cluster_columns = cluster_columns,
    AxisOrder = AxisOrder,
    show_caption = show_caption,
    x_axis_text_angle = x_axis_text_angle
  )

  out <- list(
    Plot = plot,
    Results = results,
    Models = contrast_res$Models,
    Settings = settings,
    ScalingParameters = scale_obj$Parameters,
    Warnings = contrast_res$Warnings
  )
  if (diagnostics) out$Diagnostics <- df_Diagnostics
  out$AxisOrder <- AxisOrder

  class(out) <- c("SciDataReportRPairwiseHeatmap", class(out))
  out
}

#' @export
print.SciDataReportRPairwiseHeatmap <- function(x, ...) {
  print(x$Plot)
  invisible(x)
}
