#' Plot Significant Correlations
#'
#' Plot the pairs that meet the p-value threshold in [PlotCorrelationsHeatmap()].
#' For unadjusted Pearson correlations without a grouping variable, this
#' function wraps \ifelse{latex}{\code{ggstatsplot::ggscatterstats()}}{\code{\link[ggstatsplot:ggscatterstats]{ggstatsplot::ggscatterstats()}}}. Other plots use ggplot2.
#'
#' @param data The dataset used to generate the scatterplots.
#' @param CorrelationHeatmapObject The output of the PlotCorrelationsHeatmap function.
#' @param PVar P-value column used to filter significance. Defaults to raw
#'   `"PValue"`; use `"PValueFDR"` for BH-adjusted selection.
#' @param Pthresh The significance threshold (default is 0.05).
#' @param selected_pairs Optional data frame with `XVar` and `YVar` columns;
#'   restricts plots to those pairs that also meet the P-value threshold.
#' @param group_var Optional categorical variable for point colors. In this
#'   mode the line is a pooled ordinary least-squares fit, and the displayed
#'   association remains the one calculated in the supplied heatmap object.
#' @details Each pair appears once. Adjusted plots show the residuals used
#'   in the selected heatmap, including rank transformation for partial Spearman.
#'   The data must reproduce the heatmap estimate and complete-case count.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A list of scatterplot objects for significant correlations.
#' @importFrom dplyr filter
#' @importFrom sjlabelled get_label
#' @param DataFrame \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#'
#' @references
#' Patil I (2021). Visualizations with statistical details: The
#' 'ggstatsplot' approach. Journal of Open Source Software, 6(61), 3167.
#' \doi{10.21105/joss.03167}
#'
#' @examples
#' \donttest{
#' # Build a correlation heatmap, then plot the significant pairs. Keep the
#' # predictor and outcome sets disjoint so no variable is correlated with
#' # itself.
#' ch <- PlotCorrelationsHeatmap(
#'   mtcars,
#'   predictor_vars = c("wt", "hp", "disp"),
#'   outcome_vars = c("mpg", "qsec")
#' )
#'
#' plots <- PlotSigCorrelations(mtcars, ch)
#'
#' # Display the first significant-correlation scatterplot
#' plots[[1]]
#' }
#' @export
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#' @seealso [PlotCorrelationComparisons()],
#'   [PlotCorrelationsHeatmap()],
#'   [PlotSplitCorrelationHeatmap()]
PlotSigCorrelations <- function(data,
    CorrelationHeatmapObject,
    PVar = "PValue",
    Pthresh = 0.05,
    DataFrame = lifecycle::deprecated(),
    selected_pairs = NULL,
    group_var = NULL) {
  .scidr_inference <- ScidrStartInference("PlotSigCorrelations", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "PlotSigCorrelations(DataFrame)", "PlotSigCorrelations(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data


  Plot <- CorrelationHeatmapObject

  # Extract relevant data from the Plot object
  Relabeled <- Plot$Relabel
  SigVarCombos <- ScidrSignificantPairs(Plot, PVar, Pthresh, .scidr_inference, environment())
  if (!is.null(selected_pairs)) {
    if (!is.data.frame(selected_pairs) || !all(c("XVar", "YVar") %in% names(selected_pairs))) stop("selected_pairs must be a data frame with XVar and YVar columns.")
    pair_keys <- paste(selected_pairs$XVar, selected_pairs$YVar, sep = "\r")
    SigVarCombos <- SigVarCombos[paste(SigVarCombos$XVar, SigVarCombos$YVar, sep = "\r") %in% pair_keys, , drop = FALSE]
  }
  if (!is.null(group_var)) {
    if (!is.character(group_var) || length(group_var) != 1L || is.na(group_var) || !group_var %in% names(DataFrame)) stop("group_var must name a column in data.")
    if (is.numeric(DataFrame[[group_var]])) stop("group_var must be categorical.")
  }

  vars_axes <- unique(c(SigVarCombos$XVar, SigVarCombos$YVar))
  ix <- match(SigVarCombos$XVar, vars_axes)
  iy <- match(SigVarCombos$YVar, vars_axes)
  SigVarCombos <- SigVarCombos[!duplicated(data.frame(a = pmin(ix, iy), b = pmax(ix, iy))), ]
  covars <- Plot$Covariates
  method <- Plot$method
  if (length(vars_axes)) {
    df_Numeric <- ConvertOrdinalToNumeric(DataFrame, vars_axes, TreatOrdinalAs = "Continuous",
                                         Relabel = Relabeled, ReturnMetadata = TRUE)$data
    df_Numeric <- PrepNumericData(df_Numeric, vars_axes)
  }

  # Initialize list to store scatterplot objects
  plist <- list()

  PLabel <- function(label, value) {
    if (is.finite(value) && value < 0.00001) {
      return(bquote(italic(.(label)) < "0.00001"))
    }
    bquote(italic(.(label)) == .(round(value, 5)))
  }

  # Generate scatterplots for each significant correlation
  for (i in seq_len(nrow(SigVarCombos))) {
    vx <- SigVarCombos$XVar[i]
    vy <- SigVarCombos$YVar[i]
    df_Pair <- data.frame(x = df_Numeric[[vx]], y = df_Numeric[[vy]],
                          DataFrame[, covars, drop = FALSE], check.names = FALSE)
    pair <- ScidrCorrelationPair(df_Pair, method, if (is.null(Plot$MinN)) 3 else Plot$MinN,
      if (is.null(Plot$Eps)) 1e-12 else Plot$Eps, vy, vx)
    if (!is.finite(pair$r) || pair$n != SigVarCombos$nPairs[i] ||
        !isTRUE(all.equal(pair$r, SigVarCombos$R[i], tolerance = 1e-8))) {
      stop("Scatterplot data do not reproduce the selected heatmap correlation for ", vx, " and ", vy)
    }
    df_Plot <- data.frame(x = pair$x, y = pair$y)
    if (!is.null(group_var)) df_Plot$group <- DataFrame[[group_var]][pair$rows]
    p <- ggplot2::ggplot(df_Plot, ggplot2::aes(.data$x, .data$y)) +
      ScidrAssociationTheme() + ggplot2::labs(x = vx, y = vy)
    if (is.null(group_var) && !length(covars) && method == "pearson") {
      p <- ScidrAssociationScatter(df_Plot, "x", "y")
      p$labels$x <- vx
      p$labels$y <- vy
    } else if (is.null(group_var)) {
      p <- p + ggplot2::geom_point(colour = .SciDataColorValues(1), alpha = 0.55)
    } else {
      p <- p + ggplot2::geom_point(ggplot2::aes(colour = .data$group), alpha = 0.65) +
        ggplot2::scale_colour_manual(values = .SciDataColorValues(length(unique(df_Plot$group)))) +
        ggplot2::labs(colour = ScidrDisplayLabels(DataFrame, group_var, Relabeled)[[group_var]])
    }
    if ((method == "pearson" && !is.null(group_var)) || length(covars)) {
      p <- p + ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = "grey30")
    }

    df_Plot$HoverText <- FormatPlotTooltip(
      Predictor = ScidrDisplayLabels(DataFrame, vx, Relabeled)[[vx]], X = df_Plot$x,
      Outcome = ScidrDisplayLabels(DataFrame, vy, Relabeled)[[vy]], Y = df_Plot$y,
      Group = df_Plot[["group"]], Correlation = pair$r, Pairs = pair$n,
      p = SigVarCombos$P[i], FDR = SigVarCombos$P_adj[i])
    for (j in seq_along(p$layers)) {
      if (inherits(p$layers[[j]]$geom, "GeomPoint")) {
        p$layers[[j]]$mapping$text <- ggplot2::aes(text = !!df_Plot$HoverText)$text
      }
    }

    # Customize subtitle with correlation information
    p$labels$subtitle <- bquote(paste(widehat(italic("r")) == .(SigVarCombos$R[i] %>% round(5)), ", ",
                                     .(PLabel("p", SigVarCombos$P[i])), ", ",
                                     .(PLabel("p_FDR", SigVarCombos$P_adj[i])), ", ",
                                     italic("n_pairs") == .(SigVarCombos$nPairs[i])))

    # Check if adjusted for covariates and customize caption accordingly
    covars <- Plot$Covariates
    if (!length(covars)) {
      p$labels$caption <- "Not adjusted for any covariates"
    } else {
      if (!Relabeled) {
        p$labels$caption <- paste("Adjusted for", paste(covars, collapse = ", "))
      } else {
        covarlabels <- sjlabelled::get_label(DataFrame %>% dplyr::select(dplyr::all_of(covars)), def.value = covars)
        p$labels$caption <- paste("Adjusted for", paste(covarlabels, collapse = ", "))
      }
    }

    # Change labels if Relabel is TRUE
    if (Relabeled) {
      p$labels$x <- sjlabelled::get_label(DataFrame %>% dplyr::select(dplyr::all_of(SigVarCombos$XVar[i])), def.value = SigVarCombos$XVar[i])[[1]]
      p$labels$y <- sjlabelled::get_label(DataFrame %>% dplyr::select(dplyr::all_of(SigVarCombos$YVar[i])), def.value = SigVarCombos$YVar[i])[[1]]
    }

    p$labels$caption <- paste(method, p$labels$caption, sep = " | ")
    if (length(covars)) {
      suffix <- if (method == "spearman") " (rank residual)" else " (standardized residual)"
      p$labels$x <- paste0(p$labels$x, suffix)
      p$labels$y <- paste0(p$labels$y, suffix)
    }
    # Add scatterplot object to the list
    plist[[i]] <- p
  }

  # Return the list of scatterplot objects
  return(plist)
}
