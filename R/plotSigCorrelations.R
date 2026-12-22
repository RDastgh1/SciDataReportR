#' Plot Significant Correlations
#'
#' Generate scatterplots for significant correlations based on a previously generated correlation heatmap.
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
#' @return A list of scatterplot objects for significant correlations.
#' @importFrom ggstatsplot ggscatterstats
#' @importFrom dplyr filter
#' @importFrom sjlabelled get_label
#' @param DataFrame \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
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
#' plots <- plotSigCorrelations(mtcars, ch)
#'
#' # Display the first significant-correlation scatterplot
#' plots[[1]]
#' }
#' @export
#' @section Statistical results and provenance:
#' See [inference-results] for the shared `Results` and `Metadata` contract.
plotSigCorrelations <- function(data,
    CorrelationHeatmapObject,
    PVar = "PValue",
    Pthresh = 0.05,
    DataFrame = lifecycle::deprecated(),
    selected_pairs = NULL,
    group_var = NULL) {
  .scidr_inference <- ScidrStartInference("plotSigCorrelations", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "plotSigCorrelations(DataFrame)", "plotSigCorrelations(data)")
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

  # Initialize list to store scatterplot objects
  plist <- list()

  # Generate scatterplots for each significant correlation
  for (i in seq_len(nrow(SigVarCombos))) {
    p <- if (is.null(group_var)) ScidrTryInference(ggscatterstats(DataFrame, x = !!SigVarCombos$XVar[i], y = !!SigVarCombos$YVar[i],
                        xsidehistogram.args = list(fill = "#6C568CFF", color = "black", na.rm = TRUE),
                        ysidehistogram.args = list(fill = "#607345FF", color = "black", na.rm = TRUE)
    )) else {
      ggplot2::ggplot(DataFrame, ggplot2::aes(x = .data[[SigVarCombos$XVar[i]]], y = .data[[SigVarCombos$YVar[i]]])) +
        ggplot2::geom_point(ggplot2::aes(colour = .data[[group_var]]), na.rm = TRUE) +
        ggplot2::geom_smooth(ggplot2::aes(group = 1), method = "lm", formula = y ~ x, na.rm = TRUE) +
        ggplot2::theme_bw() + ggplot2::labs(colour = ScidrDisplayLabels(DataFrame, group_var, Relabeled)[[group_var]])
    }
    if (is.null(p)) next

    # Customize subtitle with correlation information
    p$labels$subtitle <- bquote(paste(widehat(italic("r")) == .(SigVarCombos$R[i] %>% round(5)), ", ",
                                     italic("p") == .(SigVarCombos$P[i] %>% round(5)), ", " ,
                                     italic("p_FDR") == .(SigVarCombos$P_adj[i] %>% round(5)), ", ",
                                     italic("n_pairs") == .(SigVarCombos$nPairs[i])))

    # Check if adjusted for covariates and customize caption accordingly
    covars <- Plot$Covariates
    if (is.null(covars)) {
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

    # Add scatterplot object to the list
    plist[[i]] <- p
  }

  # Return the list of scatterplot objects
  return(plist)
}
