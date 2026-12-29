#' Assess agreement between two measurements
#'
#' Plot the difference between paired measurements against their mean.
#' Use measurements of the same quantity in the same units.
#'
#' @details
#' Each row is one pair. Missing values in other columns do not affect the
#' analysis. The bias is the mean of `Variable1` minus `Variable2`. The approximate 95% limits of
#' agreement are the mean difference plus or minus 1.96 SD of the differences.
#' Compare these limits with the largest clinically acceptable difference.
#' Check whether the bias or variability changes with the magnitude of the
#' measurements. Two methods can be highly correlated despite a systematic
#' difference.
#'
#' @param data A data frame containing the variables to compare.
#' @param Variable1 The name of the first variable (as a string) to compare.
#' @param Variable2 The name of the second variable (as a string) to compare.
#'
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A list containing:
#'   \item{plot}{A ggplot2 object of the Bland-Altman plot.}
#'   \item{Results}{Bias and both limits of agreement, their 95 percent confidence
#'   intervals and the number of complete pairs (`N`).}
#'   \item{stats}{A list of Bland-Altman statistics from the BlandAltmanLeh package.}
#'
#' @import ggplot2
#' @import dplyr
#' @importFrom tibble rownames_to_column
#'
#'
#' @param DataFrame \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#'
#' @references
#' `BlandAltmanLeh::bland.altman.stats()` calculates the bias and limits of
#' agreement.
#'
#' Lehnert B (2015). BlandAltmanLeh: Plots (Slightly Extended) Bland-Altman
#' Plots. R package version 0.3.1.
#' \doi{10.32614/CRAN.package.BlandAltmanLeh}
#'
#' @examples
#' # Device B reads about 2 units higher than device A.
#' truth <- rnorm(80, mean = 100, sd = 15)
#' df_Methods <- data.frame(
#'   DeviceA = truth + rnorm(80, sd = 3),
#'   DeviceB = truth + 2 + rnorm(80, sd = 3),
#'   Site = rep(c("East", "West", NA, "West"), 20)
#' )
#' df_Methods$DeviceB[1] <- NA
#' result <- PlotBlandAltman(df_Methods, "DeviceA", "DeviceB")
#' result$plot
#'
#' # All 79 pairs contribute, including those with missing site information.
#' result$Results[c("Term", "Estimate", "ConfLow", "ConfHigh", "N")]
#'
#' # A device with no systematic offset but less precise measurements
#' df_Methods$DeviceC <- truth + rnorm(80, sd = 12)
#' noisy <- PlotBlandAltman(df_Methods, "DeviceA", "DeviceC")
#' noisy$plot
#' noisy$Results[c("Term", "Estimate", "ConfLow", "ConfHigh", "N")]
#' cor(df_Methods$DeviceA, df_Methods$DeviceC)
#' @export
#'
#' @note Adapted from code written by Eran Shorer.
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#' @seealso [PlotCorrelationsHeatmap()],
#'   [PlotAssociations()]
PlotBlandAltman <- function(data,
    Variable1,
    Variable2,
    DataFrame = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue") {
  .scidr_inference <- ScidrStartInference("PlotBlandAltman", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "PlotBlandAltman(DataFrame)", "PlotBlandAltman(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data


  # Check if BlandAltmanLeh package is available
  if (!requireNamespace("BlandAltmanLeh", quietly = TRUE)) {
    stop("The package 'BlandAltmanLeh' is required for this function. Please install it using install.packages('BlandAltmanLeh').")
  }

  paired <- stats::complete.cases(DataFrame[[Variable1]], DataFrame[[Variable2]])
  DataFrame <- DataFrame[paired, , drop = FALSE]

  if (nrow(DataFrame) < 3L) {
    ScidrRecordInferenceFailure(Variable2, Variable1, "Too few complete paired observations for agreement intervals.", nrow(DataFrame))
    return(ScidrEmptyLegacyInference("PlotBlandAltman"))
  }

  # Calculate Bland-Altman statistics
  BAstats <- BlandAltmanLeh::bland.altman.stats(DataFrame[[Variable1]], DataFrame[[Variable2]])

  # Create a new data frame for plotting
  df <- data.frame(
    Average = BAstats$means,
    lowerlimit = BAstats$lower.limit,
    upperlimit = BAstats$upper.limit,
    Diffs = BAstats$diffs
  )

  # Create caption for the plot
  caption <- paste(
    "Mean Difference =", round(BAstats$lines[2], 2), "\n",
    "Limits of Agreement: [", round(BAstats$lower.limit, 2), ",", round(BAstats$upper.limit, 2), "]"
  )

  # Generate Bland-Altman plot
  p_BA <- ggplot2::ggplot(df, ggplot2::aes(x = Average, y = Diffs,
      text = FormatPlotTooltip(Average = .data$Average,
        Difference = .data$Diffs,
        Lower = .data$lowerlimit,
        Upper = .data$upperlimit))) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf,
      ymin = BAstats$CI.lines[c(1, 3, 5)], ymax = BAstats$CI.lines[c(2, 4, 6)],
      fill = "grey60", alpha = 0.3) +
    ggplot2::geom_point(shape = 16, size = 1.5, alpha = 0.5) +
    ggplot2::geom_hline(yintercept = BAstats$mean.diffs, linetype = "dashed", color = "blue", linewidth = 0.8) +
    ggplot2::geom_hline(yintercept = BAstats$upper.limit, linetype = "dashed", color = "blue", linewidth = 0.7) +
    ggplot2::geom_hline(yintercept = BAstats$lower.limit, linetype = "dashed", color = "blue", linewidth = 0.7) +
    ggplot2::theme_bw() +
    ggplot2::labs(subtitle = caption) +
    ggplot2::xlab("Averages") +
    ggplot2::ylab(paste(ScidrDisplayLabels(DataFrame, c(Variable1, Variable2), TRUE), collapse = " - "))

  return(list(plot = p_BA, stats = BAstats))
}
