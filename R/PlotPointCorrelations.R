#' Plot Point-Biserial Correlations Between Binary and Continuous Variables
#'
#' Calculates point-biserial correlations (binary vs continuous) with explicit 0/1 coding
#' where 1 == PositiveLevel from `CreateBinaryMapping()`, and renders heatmap-style tiles.
#'
#' @param data A data frame.
#' @param CatVars Character vector of binary categorical variables.
#' @param ContVars Character vector of continuous variables.
#' @param covariates Optional numeric or categorical covariates. After binary-map
#'   coding, partial Pearson correlations use the same pairwise engine as
#'   [PlotCorrelationsHeatmap()]. Tests use residual degrees of freedom
#'   `n - rank(design) - 1`, including the intercept in the design rank.
#'   Complete cases are selected separately for each pair and its covariates.
#'   Failed adjustments and pairs with fewer than three observations are unavailable.
#' @param Relabel Logical; use sjlabelled variable labels for axes.
#' @param Ordinal Set to TRUE to include ordered factors or FALSE to exclude them.
#' @param TreatOrdinalAs Keep binary groups in `CatVars` and use ordered level ranks in `ContVars`.
#'   Options are `"ByRole"`, `"Exclude"`. Supply only one ordinal option.
#' @param binary_map Optional mapping as returned by `CreateBinaryMapping()`.
#'   If NULL, a mapping is created internally for `CatVars`.
#' @return Check `$BinaryMapping` before interpreting the sign. With no covariates,
#' a positive point-biserial correlation means the group coded 1 has a higher mean.
#' Use `$Unadjusted$plot` or `$FDRCorrected$plot` for the heatmap. Review
#' `$Results`, `$Diagnostics` and `$Metadata` for individual tests.
#' @param fdr_scope Use `"matrix"` to adjust across all pairs, `"per_outcome"`
#'   across binary variables within each continuous outcome, or `"per_predictor"`
#'   across continuous outcomes within each binary variable.
#' @param cluster_rows,cluster_columns Logical; cluster continuous y-axis rows
#'   and/or binary x-axis columns using displayed correlation profiles.
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Covariates \strong{Deprecated} (since 19.15.0). Use \code{covariates} instead.
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' fit <- PlotPointCorrelationsHeatmap(
#'   data = df_All, CatVars = c("Diagnosis", "sex"),
#'   ContVars = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
#'                     "Adiponectin", "Leptin", "Fibrinogen", "MMP7"), fdr_scope = "per_predictor"
#' )
#' fit$BinaryMapping
#' fit$FDRCorrected$plot
#' @param IncludeTrendSymbol Logical; add a plus sign for `0.05 < p <= 0.10`.
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#'
#' @section Reading the plot:
#' * **Rows** show continuous measurements.
#' * **Columns** show binary variables.
#' * **Color** shows the point-biserial correlation. Check which binary level was
#'   coded as 1.
#' * **Shape and size** are fixed for the tiles. Stars indicate significance.
#' * **Missing cells**. A correlation cannot be estimated if a variable is constant
#'   or too few paired observations remain. Check whether the display hides one
#'   triangle of a symmetric matrix.
#' @seealso [PlotDirectionalHeatmaps()],
#'   [PlotPhiHeatmap()]
PlotPointCorrelationsHeatmap <- function(data,
    CatVars,
    ContVars,
    covariates = NULL,
    Relabel = TRUE,
    Ordinal = NULL,
    binary_map = NULL,
    fdr_scope = c("matrix", "per_outcome", "per_predictor"),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    IncludeTrendSymbol = FALSE,
    Data = lifecycle::deprecated(),
    Covariates = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue",
    TreatOrdinalAs = "ByRole") {
  ordinal_mode <- .OrdinalMode(Ordinal, if (!missing(TreatOrdinalAs)) TreatOrdinalAs,
    c("ByRole", "Exclude"))
  .scidr_inference <- ScidrStartInference("PlotPointCorrelationsHeatmap", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PlotPointCorrelationsHeatmap(Data)", "PlotPointCorrelationsHeatmap(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(Covariates)) {
    lifecycle::deprecate_warn("19.15.0", "PlotPointCorrelationsHeatmap(Covariates)", "PlotPointCorrelationsHeatmap(covariates)")
    covariates <- Covariates
  }
  Covariates <- covariates
  fdr_scope <- match.arg(fdr_scope)
  if (!is.logical(cluster_rows) || length(cluster_rows) != 1 || is.na(cluster_rows)) {
    stop("cluster_rows must be TRUE or FALSE.")
  }
  if (!is.logical(cluster_columns) || length(cluster_columns) != 1 || is.na(cluster_columns)) {
    stop("cluster_columns must be TRUE or FALSE.")
  }

  # ---- helpers ----
  .is_binary <- function(x) length(unique(stats::na.omit(x))) == 2

  .to01 <- function(x, var, map) {
    if (inherits(x, "haven_labelled")) x <- haven::zap_labels(x)
    pos <- map$PositiveLevel[match(var, map$Variable)]
    if (is.na(pos)) stop("No PositiveLevel found in mapping for variable: ", var)
    as.integer(as.character(x) == pos)
  }

  .label_or_name <- function(vec, nm) {
    lab <- sjlabelled::get_label(vec)
    if (is.null(lab) || is.na(lab) || lab == "") nm else lab
  }

  # ---- data prep ----
  # Checked before subsetting, which otherwise fails with base R's
  # "undefined columns selected" and never names the offending variable.
  CatVars <- ScidrValidateVariables(Data, CatVars, "CatVars")
  ContVars <- ScidrValidateVariables(Data, ContVars, "ContVars")
  if (ordinal_mode == "Exclude") {
    CatVars <- CatVars[!vapply(Data[CatVars], .IsOrdinal, logical(1))]
    ContVars <- ContVars[!vapply(Data[ContVars], .IsOrdinal, logical(1))]
  } else {
    Data <- .ScoreOrdinals(Data, ContVars)
  }
  if (!length(CatVars) || !length(ContVars)) return(ScidrEmptyLegacyInference("PlotPointCorrelationsHeatmap"))
  Covariates <- ScidrValidateVariables(Data, Covariates, "covariates")

  DataSubset <- Data[c(CatVars, ContVars, Covariates)]
  DataSubset <- ReplaceMissingLabels(DataSubset)

  vars_Degenerate <- CatVars[vapply(DataSubset[CatVars], function(x) length(unique(stats::na.omit(x))) < 2L, logical(1))]
  CatVars <- setdiff(CatVars, vars_Degenerate)
  if (!length(CatVars)) return(ScidrEmptyLegacyInference("PlotPointCorrelationsHeatmap"))
  DataSubset <- DataSubset[unique(c(CatVars, ContVars, Covariates))]

  # sanity: binaries truly binary
  nb_chk <- vapply(DataSubset[CatVars], .is_binary, logical(1))
  if (!all(nb_chk)) {
    bad <- names(nb_chk)[!nb_chk]
    stop("The following variables are not binary (exactly 2 unique non-NA values required): ",
         paste(bad, collapse = ", "))
  }

  # mapping (reuse if supplied)
  if (is.null(binary_map)) {
    binary_map <- CreateBinaryMapping(DataSubset, CatVars)
  }

  df_Coded <- DataSubset
  for (cat_var in CatVars) {
    df_Coded[[cat_var]] <- .to01(DataSubset[[cat_var]], cat_var, binary_map)
  }
  stat.test <- tidyr::expand_grid(
    ContinuousVariable = ContVars, CategoricalVariable = CatVars
  ) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(pair = list(ScidrCorrelationPair(
      data.frame(
        x = df_Coded[[ContinuousVariable]],
        y = df_Coded[[CategoricalVariable]],
        df_Coded[, Covariates, drop = FALSE], check.names = FALSE
      ),
      method = "pearson", min_n = 3, eps = 1e-12,
      yname = ContinuousVariable, xname = CategoricalVariable
    ))) %>%
    dplyr::mutate(nPairs = .data$pair$n, correlation = .data$pair$r, p_value = .data$pair$p,
                  CovariateDf = .data$pair$k, ConfLow = .data$pair$low, ConfHigh = .data$pair$high, Reason = .data$pair$reason) %>%
    dplyr::ungroup() %>%
    dplyr::select(-dplyr::all_of("pair"))

  # FDR & stars. For "per_outcome", p-values are grouped by the continuous
  # variable: outcomes are the continuous variables (ContVars), matching the
  # ANOVA/mining convention that continuous measures are the outcomes.
  stat.test$p.adj <- ApplyFDRCorrection(
    stat.test$p_value,
    fdr_scope = fdr_scope,
    outcome_ids = stat.test$ContinuousVariable,
    predictor_ids = stat.test$CategoricalVariable
  )
  stat.test$`p<.05` <- CorrelationStars(
    ScidrInferenceP(stat.test$p_value, stat.test$p.adj),
    threshold = Pthresh, IncludeTrendSymbol = IncludeTrendSymbol
  )
  stat.test$p.adj.signif <- CorrelationStars(
    stat.test$p.adj,
    threshold = Pthresh, IncludeTrendSymbol = IncludeTrendSymbol
  )

  stat.test$test <- "point biserial correlation"

  # labels for axes. ContinuousVariable is a factor, so it must be coerced to
  # character before it is used to index DataSubset: `[[` on a data frame
  # resolves a factor through its integer code and would return the wrong
  # column, silently mislabelling every row of the heatmap.
  stat.test$CategoricalVariable <- as.character(stat.test$CategoricalVariable)
  stat.test$ContinuousVariable <- as.character(stat.test$ContinuousVariable)

  if (Relabel) {
    stat.test$XLabel <- vapply(
      stat.test$CategoricalVariable,
      function(v) .label_or_name(DataSubset[[v]], v), character(1)
    )
    stat.test$YLabel <- vapply(
      stat.test$ContinuousVariable,
      function(v) .label_or_name(DataSubset[[v]], v), character(1)
    )
  } else {
    stat.test$XLabel <- stat.test$CategoricalVariable
    stat.test$YLabel <- stat.test$ContinuousVariable
  }

  AxisOrder <- .OrderHeatmapAxes(
    stat.test, row_id = "ContinuousVariable", column_id = "CategoricalVariable",
    value = "correlation", row_order = ContVars, column_order = CatVars,
    cluster_rows = cluster_rows, cluster_columns = cluster_columns
  )
  x_axis_labels <- stats::setNames(
    stat.test$XLabel[match(AxisOrder$columns, stat.test$CategoricalVariable)],
    AxisOrder$columns
  )
  y_axis_labels <- stats::setNames(
    stat.test$YLabel[match(AxisOrder$rows, stat.test$ContinuousVariable)],
    AxisOrder$rows
  )
  stat.test$XOrder <- factor(stat.test$CategoricalVariable, levels = AxisOrder$columns)
  stat.test$YOrder <- factor(stat.test$ContinuousVariable, levels = rev(AxisOrder$rows))

  # tooltip
  PlotText <- paste0(
    "</br>Cat Var Label: ", stat.test$XLabel,
    "</br> Cat Var: ",      stat.test$CategoricalVariable,
    "</br> Cont Var Label: ", stat.test$YLabel,
    "</br> Cont Var: ",       stat.test$ContinuousVariable,
    "</br> P-Value: ", signif(stat.test$p_value, 3), " ", stat.test$`p<.05`,
    "</br> FDR-corrected P: ", signif(stat.test$p.adj, 3), " ", stat.test$p.adj.signif,
    "</br> nPairs: ", stat.test$nPairs
  )

  # ---- plots ----
  p <- ggplot2::ggplot(
    stat.test,
    ggplot2::aes(y = YOrder, x = XOrder, fill = correlation, text = PlotText)
  ) +
    ggplot2::geom_tile() +
    ggplot2::geom_text(ggplot2::aes(label = `p<.05`), color = "black") +
    ggplot2::scale_fill_gradient2(limits = c(-1, 1),
                                  low = scales::muted("#FFA500"),
                                  high = scales::muted("#008080")) +
    ggplot2::scale_x_discrete(labels = x_axis_labels) +
    ggplot2::scale_y_discrete(labels = y_axis_labels) +
    ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 7, color = "grey40"),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_text(size = 7),
      legend.text  = ggplot2::element_text(size = 15),
      axis.text.x  = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1)
    ) +
    ggplot2::labs(fill = expression(r[pb]))

  p_FDR <- ggplot2::ggplot(
    stat.test,
    ggplot2::aes(y = YOrder, x = XOrder, fill = correlation, text = PlotText)
  ) +
    ggplot2::geom_tile() +
    ggplot2::geom_text(ggplot2::aes(label = p.adj.signif), color = "black") +
    ggplot2::scale_fill_gradient2(limits = c(-1, 1),
                                  low = scales::muted("#FFA500"),
                                  high = scales::muted("#008080")) +
    ggplot2::scale_x_discrete(labels = x_axis_labels) +
    ggplot2::scale_y_discrete(labels = y_axis_labels) +
    ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 7, color = "grey40"),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_text(size = 7),
      legend.text  = ggplot2::element_text(size = 15),
      axis.text.x  = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1)
    ) +
    ggplot2::labs(fill = expression(r[pb]))

  # ---- return ----
  p <- p + ggplot2::labs(subtitle = if (.scidr_inference$PVar == "PValueFDR") ScidrAdjustedSignificanceSubtitle(fdr_scope) else "Significance: raw p-values (no multiple-comparison correction)")
  p_FDR <- p_FDR + ggplot2::labs(subtitle = ScidrAdjustedSignificanceSubtitle(fdr_scope))

  M     <- list(PvalTable = stat.test, plot = p)
  M_FDR <- list(PvalTable = stat.test, plot = p_FDR)

  out <- list(
    Unadjusted    = M,
    FDRCorrected  = M_FDR,
    method        = "R_pb",
    Relabel       = Relabel,
    AxisOrder     = AxisOrder,
    Covariates    = Covariates,
    BinaryMapping = binary_map
  )
  # Standardized p-value element aliases (old names kept)
  out$p <- out$Unadjusted
  out$p_fdr <- out$FDRCorrected
  return(out)
}
