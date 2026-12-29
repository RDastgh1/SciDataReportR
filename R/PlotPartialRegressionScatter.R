#' Partial Regression Plot
#'
#' Generate a partial regression plot for a specified independent and dependent variable
#' while adjusting for covariates. In addition to the figure, key parameters such as
#' the correlation method, whether relabeling was used, the covariates, R-squared, p-value, and sample size
#' are returned.
#'
#' @param data The dataset to use.
#' @param IndepVar A string specifying the independent variable.
#'   Ordered measurements use level ranks (1, 2, 3, ...).
#' @param DepVar A string specifying the dependent variable.
#' @param covariates A character vector of covariate names for adjustment. Defaults to NULL.
#' @param Relabel Logical indicating whether to use labelled names from the data (using sjlabelled::get_label). Defaults to TRUE.
#'
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A list containing:
#' \item{plot}{A ggplot2 object representing the partial regression plot.}
#' \item{method}{The correlation method (as provided).}
#' \item{Relabel}{Logical; whether relabeling was applied.}
#' \item{Covariates}{The vector of covariates.}
#' \item{r2}{The R-squared of the partial regression model.}
#' \item{p_value}{The p-value for the independent variable coefficient.}
#' \item{n}{The sample size (number of complete cases).}
#' \item{equation}{The regression equation string.}
#'
#' @import ggplot2
#' @importFrom sjlabelled get_label
#' @param DataFrame \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Covariates \strong{Deprecated} (since 19.15.0). Use \code{covariates} instead.
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' result <- PlotPartialRegressionScatter(
#'   df_All,
#'   IndepVar = "age",
#'   DepVar = "AXL",
#'   covariates = "Adiponectin"
#' )
#'
#' result$plot
#' @export
#'
#'
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#' @seealso [PlotAssociations()],
#'   [PlotSigAssociations()]
PlotPartialRegressionScatter <- function(data,
    IndepVar,
    DepVar,
    covariates = NULL,
    Relabel = TRUE,
    DataFrame = lifecycle::deprecated(),
    Covariates = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue") {
  .scidr_inference <- ScidrStartInference("PlotPartialRegressionScatter", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "PlotPartialRegressionScatter(DataFrame)", "PlotPartialRegressionScatter(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data
  if (lifecycle::is_present(Covariates)) {
    lifecycle::deprecate_warn("19.15.0", "PlotPartialRegressionScatter(Covariates)", "PlotPartialRegressionScatter(covariates)")
    covariates <- Covariates
  }
  Covariates <- covariates


  # Subset complete cases for the relevant variables.
  allVars <- c(IndepVar, DepVar, Covariates)
  DataFrame <- .ScoreOrdinals(DataFrame, c(IndepVar, DepVar))
  DataSub <- DataFrame[complete.cases(DataFrame[, allVars]), ]

  if (nrow(DataSub) < length(Covariates) + 3L) {
    ScidrRecordInferenceFailure(DepVar, IndepVar, "Too few complete observations for partial regression.", nrow(DataSub))
    return(ScidrEmptyLegacyInference("PlotPartialRegressionScatter"))
  }

  # If covariates are provided, residualize the independent and dependent variables.
  if (!is.null(Covariates)) {
    # Residualize the independent variable.
    f_indep <- ScidrRegressionFormula(Covariates, outcome = IndepVar)
    model_indep <- ScidrTryInference(ScidrObserveInference(lm(f_indep, data = DataSub)))
    if (is.null(model_indep)) return(ScidrEmptyLegacyInference("PlotPartialRegressionScatter"))
    DataSub[[paste0(IndepVar, "_resid")]] <- resid(model_indep)

    # Residualize the dependent variable.
    f_dep <- ScidrRegressionFormula(Covariates, outcome = DepVar)
    model_dep <- ScidrTryInference(ScidrObserveInference(lm(f_dep, data = DataSub)))
    if (is.null(model_dep)) return(ScidrEmptyLegacyInference("PlotPartialRegressionScatter"))
    DataSub[[paste0(DepVar, "_resid")]] <- resid(model_dep)
  } else {
    DataSub[[paste0(IndepVar, "_resid")]] <- DataSub[[IndepVar]]
    DataSub[[paste0(DepVar, "_resid")]] <- DataSub[[DepVar]]
  }

  # Fit the partial regression model: regress the dependent residuals on the independent residuals.
  partial_model <- ScidrTryInference(ScidrObserveInference(lm(ScidrRegressionFormula(
                      paste0(IndepVar, "_resid"), outcome = paste0(DepVar, "_resid")),
                      data = DataSub)))
  if (is.null(partial_model)) return(ScidrEmptyLegacyInference("PlotPartialRegressionScatter"))
  summary_model <- summary(partial_model)
  coef_model <- coef(partial_model)
  r2 <- summary_model$r.squared
  n <- nrow(DataSub)
  p_val <- summary_model$coefficients[2, 4]

  # Build the regression equation string for the subtitle.
  eqString <- paste0("Residual ", DepVar, " = ", round(coef_model[1], 2),
                     " + ", round(coef_model[2], 2), " * ", tolower(paste0(IndepVar, "_resid")),
                     " | R-squared = ", round(r2, 2),
                     ", n = ", n,
                     ", p = ", formatC(p_val, format = "f", digits = 3))

  # Prepare the caption text to indicate the covariates.
  if (!is.null(Covariates)) {
    if (!Relabel) {
      capText <- paste("Adjusted for", paste(Covariates, collapse = ", "))
    } else {
      covarLabels <- sjlabelled::get_label(DataFrame[, Covariates], def.value = Covariates)
      capText <- paste("Adjusted for", paste(covarLabels, collapse = ", "))
    }
  } else {
    capText <- "Not adjusted for any covariates"
  }

  # Prepare axis labels.
  xLabel <- paste0(IndepVar, "_residual")
  yLabel <- paste("Residualized", DepVar)
  if (Relabel) {
    xLabel <- sjlabelled::get_label(DataFrame[[IndepVar]], def.value = IndepVar)
    yLabel <- sjlabelled::get_label(DataFrame[[DepVar]], def.value = DepVar)
  }

  # Create the ggplot object.
  plotObj <- ggplot(DataSub, aes(x = .data[[paste0(IndepVar, "_resid")]], y = .data[[paste0(DepVar, "_resid")]])) +
    geom_point() +
    geom_smooth(method = "lm", se = FALSE, color = "blue") +
    labs(title = "Partial Regression Plot",
         subtitle = eqString,
         x = xLabel,
         y = yLabel,
         caption = capText) +
    theme_minimal()

  plotObj$layers[[1]]$mapping <- ggplot2::aes(text = FormatPlotTooltip(
    `Predictor residual` = .data[[paste0(IndepVar, "_resid")]],
    `Outcome residual` = .data[[paste0(DepVar, "_resid")]],
    `R squared` = r2, p = p_val, N = n))

  # Return a list with the plot and key parameters.
  return(list(
    plot = plotObj,
    Relabel = Relabel,
    Covariates = Covariates,
    r2 = r2,
    p_value = p_val,
    n = n,
    equation = eqString
  ))
}
