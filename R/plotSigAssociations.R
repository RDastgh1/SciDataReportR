#' Plot group differences selected from an ANOVA matrix
#'
#' This wrapper for \ifelse{latex}{\code{ggstatsplot::ggbetweenstats()}}{\code{\link[ggstatsplot:ggbetweenstats]{ggstatsplot::ggbetweenstats()}}} plots the group
#' comparisons that meet the p-value threshold in [PlotAnovaRelationshipsMatrix()].
#' Each plot shows the individual observations and distributions by group.
#'
#' @details
#' `PVar` determines which comparisons are plotted. The subtitle comes
#' from a new comparison of the observed values by group. If the matrix
#' included covariates or a multiple-comparison correction, use the matrix
#' results for the adjusted p-values.
#'
#' @param data The data frame used to create the ANOVA matrix.
#' @param AnovaMatrixObject The output of the PlotAnovaRelationshipsMatrix function.
#' @param PVar P-value column used to filter significance. Defaults to raw
#'   `"PValue"`; use `"PValueFDR"` for BH-adjusted selection.
#' @param Pthresh The significance threshold (default is 0.05).
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A list of group comparison plots. Use `plots[[1]]` to view the
#'   first plot when at least one comparison meets the threshold.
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
#' # Build an ANOVA relationships matrix, then plot the significant pairs
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' av <- PlotAnovaRelationshipsMatrix(
#'   df_All,
#'   CatVars = c("Diagnosis", "sex"),
#'   ContVars = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
#'                     "Adiponectin", "Leptin", "Fibrinogen", "MMP7")
#' )
#'
#' plots <- PlotSigAssociations(df_All, av, PVar = "PValueFDR")
#'
#' # Display the first significant-association plot
#' if (length(plots)) plots[[1]]
#' }
#' @export
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#' @seealso [PlotAssociations()],
#'   [PlotPartialRegressionScatter()]
PlotSigAssociations <- function(data,
    AnovaMatrixObject,
    PVar = "PValue",
    Pthresh = 0.05,
    DataFrame = lifecycle::deprecated()) {
  .scidr_inference <- ScidrStartInference("PlotSigAssociations", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "PlotSigAssociations(DataFrame)", "PlotSigAssociations(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data

  DataFrame <- as.data.frame(DataFrame)
  Plot <- AnovaMatrixObject

  # Extract relevant data from the Plot object
  Relabeled <- Plot$Relabel
  SigVarCombos <- ScidrSignificantPairs(Plot, PVar, Pthresh, .scidr_inference, environment())

  # Initialize list to store scatterplot objects
  plist <- list()

  # Draw each group comparison selected from the matrix.
  for (i in seq_len(nrow(SigVarCombos))) {
    categorical_var <- as.character(SigVarCombos$CategoricalVariable[i])
    continuous_var <- as.character(SigVarCombos$ContinuousVariable[i])
    labels <- ScidrDisplayLabels(DataFrame, c(categorical_var, continuous_var), Relabeled)
    p <- ScidrTryInference(ScidrAssociationGroups(
      DataFrame, categorical_var, continuous_var,
      xlab = labels[[categorical_var]], ylab = labels[[continuous_var]]
    ))
    if (is.null(p)) next

    # Customize subtitle with correlation information
    # p$labels$subtitle <- bquote(paste(widehat(italic("r")) == .(SigVarCombos$R[i] %>% round(5)), ", ",
    #                                  italic("p") == .(SigVarCombos$P[i] %>% round(5)), ", " ,
    #                                  italic("p_FDR") == .(SigVarCombos$P_adj[i] %>% round(5)), ", ",
    #                                  italic("n_pairs") == .(SigVarCombos$nPairs[i])))
    #
    # Check if adjusted for covariates and customize caption accordingly
    # covars <- Plot$Covariates
    # if (is.null(covars)) {
    #   p$labels$caption <- "Not adjusted for any covariates"
    # } else {
    #   if (!Relabeled) {
    #     p$labels$caption <- paste("Adjusted for", covars)
    #   } else {
    #     covarlabels <- sjlabelled::get_label(DataFrame %>% select(covars))
    #     p$labels$caption <- paste("Adjusted for", covarlabels)
    #   }
    # }
    #
    plist[[i]] <- p
  }

  # Return the list of scatterplot objects
  return(plist)
}
