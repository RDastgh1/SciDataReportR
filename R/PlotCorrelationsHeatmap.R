
#' Plot correlations heatmap
#'
#' Computes correlations or partial correlations and plots a heatmap.
#' Handles:
#' - continuous + categorical covariates
#' - labelled data
#' - non-syntactic names
#' - sparse real-world datasets
#' - ordinal variables
#' - partial correlations via residualization
#' @param data data.frame
#' @param predictor_vars character vector
#' @param outcome_vars character vector
#' @param covariates Optional numeric or categorical covariates. Pearson partial
#'   correlations use pair-specific complete cases and residual degrees of
#'   freedom `n - rank(design) - 1` (design includes the intercept).
#' @param method Pearson, Spearman or Kendall. Adjusted Spearman uses average
#'   ranks for both variables and numeric covariates before residualization,
#'   with approximate t inference using residual degrees of freedom. Adjusted
#'   Kendall is unavailable. Pearson intervals use the Fisher transformation.
#'   Failed adjustments are excluded from testing and correction.
#' @param Relabel use labels
#' @param TreatOrdinalAs How ordinal variables are handled. `"Continuous"`
#' includes ordinal scores and `"Exclude"` omits them.
#' @param Ordinal TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered factors.
#' @param min_n minimum complete rows
#' @param eps Minimum residual variance after standardizing both variables.
#' @param fdr_scope BH across distinct testable pairs (`"matrix"`), within
#'   each column (`"per_outcome"`) or within each row (`"per_predictor"`).
#'   Variables are never tested against themselves.
#' @param cluster_rows,cluster_columns Logical; cluster predictor rows and/or
#'   outcome columns from their displayed correlation profiles. Defaults retain
#'   the caller-supplied variable order.
#' @param triangle Display `"full"` (default), `"upper"`, or `"lower"` half of
#'   a symmetric correlation matrix. This affects the plot only; returned
#'   matrices remain complete. Triangle display is applied only when the same
#'   variables occur on both axes.
#'
#' @return Use `$Unadjusted$plot` and `$FDRCorrected$plot` to view the heatmaps.
#' Each branch contains `r`, `p` and `npairs` matrices. Check `npairs` for the
#' number of observations contributing to each cell and `$Diagnostics` for
#' unavailable comparisons. `$Results` and `$Metadata` contain the long-form
#' results and settings. `$p` and `$p_fdr` alias the two branches.
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param xVars \strong{Deprecated} (since 19.15.0). Use \code{predictor_vars} instead.
#' @param yVars \strong{Deprecated} (since 19.15.0). Use \code{outcome_vars} instead.
#' @param covars \strong{Deprecated} (since 19.15.0). Use \code{covariates} instead.
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' # Attach labels for readable axes
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' # Square heatmap: the same 10 variables on both axes
#' vars_Biomarkers <- c("age", "AXL", "Adiponectin", "Alpha_1_Antitrypsin",
#'           "Alpha_2_Macroglobulin", "Apolipoprotein_A1", "Apolipoprotein_B",
#'           "C_Reactive_Protein", "Cortisol", "Insulin")
#'
#' square <- PlotCorrelationsHeatmap(
#'   df_All,
#'   predictor_vars = vars_Biomarkers,
#'   outcome_vars = vars_Biomarkers
#' )
#' square$Unadjusted$plot
#' square$FDRCorrected$plot
#'
#' # Show each symmetric pair once; estimates and p-value matrices stay full.
#' upper <- PlotCorrelationsHeatmap(
#'   df_All,
#'   predictor_vars = vars_Biomarkers,
#'   outcome_vars = vars_Biomarkers,
#'   triangle = "upper"
#' )
#' upper$FDRCorrected$plot
#'
#' # Rectangular heatmap: different variables on x and y
#' rectangular <- PlotCorrelationsHeatmap(
#'   df_All,
#'   predictor_vars = c("age", "AXL", "Adiponectin", "Cortisol", "Insulin"),
#'   outcome_vars = c("Apolipoprotein_A1", "Apolipoprotein_B",
#'                    "C_Reactive_Protein", "Ferritin", "Leptin")
#' )
#' rectangular$Unadjusted$plot
#' @param IncludeTrendSymbol Logical; add a plus sign for `0.05 < p <= 0.10`.
#' @section Interactive visualization:
#' For a single returned ggplot named `p`, use `SciDataReportR::MakeInteractive(p)`
#' to inspect method, coefficient, paired count, confidence bounds and p-values.
#' Supported tile maps use ggiraph to keep cell labels aligned.
#' For direct Plotly conversion use `plotly::ggplotly(p, tooltip = "text")`.
#' @export

#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#'
#' @section Reading the plot:
#' * **Rows** show predictors.
#' * **Columns** show outcomes.
#' * **Color** shows the signed correlation.
#' * **Shape and size** are fixed for the tiles. Stars indicate significance.
#' * **Missing cells**. A correlation cannot be estimated if a variable is constant
#'   or too few paired observations remain. Check whether the display hides one
#'   triangle of a symmetric matrix.
#' @seealso [See full example](https://rdastgh1.github.io/SciDataReportR/articles/PlotCorrelationsHeatmap.html)
#' @seealso [PlotBlandAltman()],
#'   [PlotAssociations()],
#'   [PlotCorrelationComparisons()],
#'   [PlotSplitCorrelationHeatmap()]
PlotCorrelationsHeatmap <- function(data,
    predictor_vars = NULL,
    outcome_vars = NULL,
    covariates = NULL,
    method = "pearson",
    Relabel = TRUE,
    Ordinal = NULL,
    TreatOrdinalAs = "Categorical",
    min_n = 3,
    eps = 1e-12,
    fdr_scope = c("matrix", "per_outcome", "per_predictor"),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    triangle = c("full", "upper", "lower"),
    IncludeTrendSymbol = FALSE,
    Data = lifecycle::deprecated(),
    xVars = lifecycle::deprecated(),
    yVars = lifecycle::deprecated(),
    covars = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue") {
  .scidr_inference <- ScidrStartInference("PlotCorrelationsHeatmap", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PlotCorrelationsHeatmap(Data)", "PlotCorrelationsHeatmap(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(xVars)) {
    lifecycle::deprecate_warn("19.15.0", "PlotCorrelationsHeatmap(xVars)", "PlotCorrelationsHeatmap(predictor_vars)")
    predictor_vars <- xVars
  }
  xVars <- predictor_vars
  if (lifecycle::is_present(yVars)) {
    lifecycle::deprecate_warn("19.15.0", "PlotCorrelationsHeatmap(yVars)", "PlotCorrelationsHeatmap(outcome_vars)")
    outcome_vars <- yVars
  }
  yVars <- outcome_vars
  if (lifecycle::is_present(covars)) {
    lifecycle::deprecate_warn("19.15.0", "PlotCorrelationsHeatmap(covars)", "PlotCorrelationsHeatmap(covariates)")
    covariates <- covars
  }
  covars <- covariates

  if (!is.null(Ordinal)) {
    TreatOrdinalAs <- .OrdinalMode(Ordinal, if (!missing(TreatOrdinalAs)) TreatOrdinalAs,
      c("Continuous", "Exclude"))
  }
  TreatOrdinalAs <- match.arg(TreatOrdinalAs, c("Categorical", "Continuous", "Both", "Exclude"))
  if (TreatOrdinalAs %in% c("Categorical", "Both")) {
    if (TreatOrdinalAs == "Both") stop("TreatOrdinalAs = 'Both' is not meaningful for PlotCorrelationsHeatmap().", call. = FALSE)
    TreatOrdinalAs <- "Exclude"
  }

  fdr_scope <- match.arg(fdr_scope)
  triangle <- match.arg(triangle)
  if (!is.logical(cluster_rows) || length(cluster_rows) != 1 || is.na(cluster_rows)) {
    stop("cluster_rows must be TRUE or FALSE.")
  }
  if (!is.logical(cluster_columns) || length(cluster_columns) != 1 || is.na(cluster_columns)) {
    stop("cluster_columns must be TRUE or FALSE.")
  }

  `%||%` <- function(x, y) {
    if (is.null(x)) y else x
  }

  # =========================================================
  # Validation
  # =========================================================

  if (!is.data.frame(Data)) {
    stop("Data must be a data.frame.")
  }

  if (!is.numeric(eps) || length(eps) != 1L || !is.finite(eps) || eps < 0) {
    stop("eps must be a finite nonnegative variance tolerance.")
  }
  if (!is.numeric(min_n) || length(min_n) != 1L || !is.finite(min_n) || min_n < 1 || min_n != floor(min_n)) {
    stop("min_n must be a positive integer.")
  }
  method <- tolower(method)

  if (!method %in% c("pearson", "spearman", "kendall")) {
    stop("method must be pearson, spearman, or kendall")
  }

  Data <- ScidrApplyDisplayLabels(Data, names(Data), Relabel)

  # =========================================================
  # Determine variables
  # =========================================================

  if (is.null(xVars)) {

    xVars <- GetNumVars(
      Data,
      Ordinal = identical(TreatOrdinalAs, "Continuous")
    )
  }

  if (is.null(yVars)) {

    yVars <- xVars
  }

  # Names the user supplied must exist. Silently intersecting them away used to
  # shrink the result matrix without any signal that a name was misspelled, and
  # for covariates it left unadjusted correlations reported as adjusted. Checked
  # against the frame as supplied, before ordinal handling renames anything.
  xVars <- ScidrValidateVariables(Data, xVars, "predictor_vars")
  yVars <- ScidrValidateVariables(Data, yVars, "outcome_vars")
  ScidrValidateVariables(Data, covars, "covariates")

  ordinal <- ConvertOrdinalToNumeric(
    Data, unique(c(xVars, yVars)), TreatOrdinalAs = TreatOrdinalAs,
    Relabel = Relabel, ReturnMetadata = TRUE
  )
  Data <- ordinal$data
  xVars <- intersect(xVars, ordinal$variables)
  yVars <- intersect(yVars, ordinal$variables)

  covars_in <- covars

  # Any covariate lost here was dropped by ordinal handling, not misspelled --
  # that case is reported through `CovariatesMissing`.
  covars <- intersect(
    as.character(covars %||% character(0)),
    names(Data)
  )

  covars_missing <- setdiff(
    covars_in %||% character(0),
    covars
  )

  all_vars <- unique(
    c(xVars, yVars, covars)
  )

  # =========================================================
  # Early exit
  # =========================================================

  if (
    length(xVars) == 0 ||
    length(yVars) == 0
  ) {

    empty_plot <- ggplot2::ggplot() +
      ggplot2::geom_blank() +
      ggplot2::theme_bw() +
      ggplot2::labs(
        subtitle = "No valid variables"
      )

    z <- matrix(
      numeric(0),
      0,
      0
    )

    out <- list(
      Unadjusted = list(
        r = z,
        p = z,
        npairs = z,
        plot = empty_plot
      ),
      FDRCorrected = list(
        r = z,
        p = z,
        npairs = z,
        plot = empty_plot
      ),
      method = method,
      Relabel = Relabel,
      AxisOrder = list(
        rows = character(0), columns = character(0),
        cluster_rows = cluster_rows, cluster_columns = cluster_columns
      ),
      Covariates = covars,
      CovariatesMissing = covars_missing
    )
    out$p <- out$Unadjusted
    out$p_fdr <- out$FDRCorrected
    return(out)
  }

  # =========================================================
  # Prepare numeric vars ONLY
  # =========================================================

  corr_vars <- unique(
    c(xVars, yVars)
  )

  DataCorr <- PrepNumericData(
    Data,
    corr_vars
  )

  DataCorr <- as.data.frame(
    DataCorr,
    check.names = FALSE
  )

  # =========================================================
  # Preserve covariates separately
  # =========================================================

  CovarData <- Data[, covars, drop = FALSE]

  # safer categorical handling
  for (nm in names(CovarData)) {

    x <- CovarData[[nm]]

    if (
      is.character(x) ||
      is.logical(x)
    ) {
      CovarData[[nm]] <- factor(x)
    }

    # preserve labelled categorical variables
    if (
      inherits(x, "haven_labelled") &&
      !is.numeric(x)
    ) {
      CovarData[[nm]] <- factor(as.character(x))
    }
  }

  # =========================================================
  # Initialize matrices
  # =========================================================

  MC <- matrix(
    NA_real_,
    nrow = length(xVars),
    ncol = length(yVars),
    dimnames = list(xVars, yVars)
  )

  MP <- MC
  MN <- MK <- MLow <- MHigh <- MC
  MReason <- matrix(NA_character_, nrow(MC), ncol(MC), dimnames = dimnames(MC))

  # =========================================================
  # Main loop
  # =========================================================

  for (xi in seq_along(xVars)) {

    for (yi in seq_along(yVars)) {

      xname <- xVars[xi]
      yname <- yVars[yi]

      if (xname == yname) next

      # -----------------------------------
      # Build temporary dataset
      # -----------------------------------

      df_tmp <- data.frame(
        x = DataCorr[[xname]],
        y = DataCorr[[yname]],
        CovarData[, covars, drop = FALSE],
        check.names = FALSE
      )

      pair_result <- ScidrCorrelationPair(df_tmp, method, min_n, eps, yname, xname)
      MC[xi, yi] <- pair_result$r
      MP[xi, yi] <- pair_result$p
      MN[xi, yi] <- pair_result$n
      MK[xi, yi] <- pair_result$k
      MLow[xi, yi] <- pair_result$low
      MHigh[xi, yi] <- pair_result$high
      MReason[xi, yi] <- pair_result$reason

    }
  }

  # =========================================================
  # Symmetric cleanup
  # =========================================================

  M_FDR <- CorrelationAdjust(MP, fdr_scope)

  # =========================================================
  # Plot dataframe
  # =========================================================

  plot.data <- expand.grid(
    XVar = xVars,
    YVar = yVars,
    stringsAsFactors = FALSE
  )

  plot.data$R <- as.vector(MC)
  plot.data$P <- as.vector(MP)
  plot.data$P_adj <- as.vector(M_FDR)
  plot.data$nPairs <- as.vector(MN)
  plot.data$CovariateDf <- as.vector(MK)
  plot.data$ConfLow <- as.vector(MLow)
  plot.data$ConfHigh <- as.vector(MHigh)
  plot.data$Reason <- as.vector(MReason)

  plot.data$stars <- CorrelationStars(
    ScidrInferenceP(plot.data$P, plot.data$P_adj),
    threshold = Pthresh, IncludeTrendSymbol = IncludeTrendSymbol
  )
  plot.data$stars_FDR <- CorrelationStars(
    plot.data$P_adj,
    threshold = Pthresh, IncludeTrendSymbol = IncludeTrendSymbol
  )

  # =========================================================
  # Labels
  # =========================================================

  if (Relabel) {

    xlabels <- stats::setNames(

      sjlabelled::get_label(
        Data[, xVars, drop = FALSE],
        def.value = xVars
      ),

      xVars
    )

    ylabels <- stats::setNames(

      sjlabelled::get_label(
        Data[, yVars, drop = FALSE],
        def.value = yVars
      ),

      yVars
    )

    plot.data$XLabel <- xlabels[
      plot.data$XVar
    ]

    plot.data$YLabel <- ylabels[
      plot.data$YVar
    ]

  } else {

    plot.data$XLabel <- plot.data$XVar
    plot.data$YLabel <- plot.data$YVar
  }

  triangle_display <- .ResolveHeatmapTriangle(
    data = plot.data,
    row_id = "XVar",
    column_id = "YVar",
    value = "R",
    row_order = xVars,
    column_order = yVars,
    cluster_rows = cluster_rows,
    cluster_columns = cluster_columns,
    triangle = triangle
  )
  AxisOrder <- triangle_display$AxisOrder
  plot.data_display <- triangle_display$PlotData
  measure <- paste(switch(method, pearson = "Pearson", spearman = "Spearman",
                          kendall = "Kendall"), "correlation")
  if (length(covars)) measure <- paste("Partial", measure)
  plot.data_display$PlotText <- paste0(
    ScidrPairHover(plot.data_display$XLabel, plot.data_display$YLabel,
                   plot.data_display$P, plot.data_display$P_adj, measure,
                   plot.data_display$R, plot.data_display$nPairs),
    ScidrHoverField("CI lower bound", plot.data_display$ConfLow),
    ScidrHoverField("CI upper bound", plot.data_display$ConfHigh),
    ScidrHoverField("Status", plot.data_display$Reason)
  )
  if (Relabel) {
    x_axis_labels <- stats::setNames(xlabels[AxisOrder$rows], AxisOrder$rows)
    y_axis_labels <- stats::setNames(ylabels[AxisOrder$columns], AxisOrder$columns)
  } else {
    x_axis_labels <- stats::setNames(AxisOrder$rows, AxisOrder$rows)
    y_axis_labels <- stats::setNames(AxisOrder$columns, AxisOrder$columns)
  }
  plot.data$XOrder <- factor(plot.data$XVar, levels = rev(AxisOrder$rows))
  plot.data$YOrder <- factor(plot.data$YVar, levels = AxisOrder$columns)
  plot.data_display$XOrder <- factor(plot.data_display$XVar, levels = rev(AxisOrder$rows))
  plot.data_display$YOrder <- factor(plot.data_display$YVar, levels = AxisOrder$columns)

  # =========================================================
  # Plot helper
  # =========================================================

  BuildPlot <- function(
    plot.data_display,
    starvar
  ) {

    ggplot2::ggplot(
      plot.data_display,
      ggplot2::aes(
        x = YOrder,
        y = XOrder,
        fill = R, text = .data$PlotText
      )
    ) +

      ggplot2::geom_tile(
        color = "white",
        linewidth = 0.2
      ) +

      ggplot2::geom_text(
        ggplot2::aes(
          label = .data[[starvar]]
        ),
        size = 4
      ) +

      ggplot2::scale_fill_gradient2(
        high = "#2166AC",
        mid = "white",
        low = "#B2182B",
        midpoint = 0,
        limits = c(-1, 1),
        na.value = "grey90",
        name = "r"
      ) +

      ggplot2::scale_x_discrete(labels = y_axis_labels) +

      ggplot2::scale_y_discrete(labels = x_axis_labels) +

      ggplot2::labs(subtitle = if (starvar == "stars" && .scidr_inference$PVar != "PValueFDR") "Significance: raw p-values (no multiple-comparison correction)" else ScidrAdjustedSignificanceSubtitle(fdr_scope)) +
      ScidrMatrixTheme()
  }

  P <- BuildPlot(
    plot.data_display,
    "stars"
  )

  P_FDR <- BuildPlot(
    plot.data_display,
    "stars_FDR"
  )

  # =========================================================
  # Return
  # =========================================================

  out <- list(

    Unadjusted = list(
      r = MC,
      p = MP,
      npairs = MN,
      plot = P
    ),

    FDRCorrected = list(
      r = MC,
      p = M_FDR,
      npairs = MN,
      plot = P_FDR
    ),

    method = method,
    Relabel = Relabel,
    AxisOrder = AxisOrder,
    Triangle = triangle,
    Reason = MReason,
    CovariateDf = MK,
    ConfLow = MLow, ConfHigh = MHigh,
    Eps = eps,
    MinN = min_n,
    Covariates = covars,
    CovariatesMissing = covars_missing
  )

  # Standardized p-value element aliases (old names kept)
  out$p <- out$Unadjusted
  out$p_fdr <- out$FDRCorrected
  out
}
