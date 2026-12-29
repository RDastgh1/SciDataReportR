#' Plot Time Distribution
#'
#' Plot the distribution of time-based data.
#'
#' @param data The data frame containing the time-based data.
#' @param DateVariable Name of a Date, POSIXt or numeric elapsed-time column.
#' @param time_unit Input unit for numeric values, one of days, weeks, months or years.
#'   When omitted, retain the original numbers and column label.
#' @param display_unit Optional target unit. Requires time_unit. A week is 7 days,
#'   a month averages 30.4375 days and a year averages 365.25 days.
#' @param orientation Vertical (earliest at top) or horizontal (earliest at left).
#'   Calendar dates are displayed as decimal years.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly uses the displayed distribution and available summaries. Some custom layers may be omitted.
#'
#' @return A ggplot object displaying the distribution of time-based data.
#' @importFrom ggplot2 ggplot geom_boxplot scale_y_reverse theme_linedraw
#' @importFrom dplyr %>%
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#'
#' @references
#' The distribution and dot layers use `ggdist::stat_halfeye()` and
#' `ggdist::stat_dots()`.
#'
#' Kay M (2024). ggdist: Visualizations of Distributions and Uncertainty in
#' the Grammar of Graphics. IEEE Transactions on Visualization and Computer
#' Graphics, 30(1), 414-424. \doi{10.1109/TVCG.2023.3327195}
#'
#' @examples
#' set.seed(1)
#' df <- data.frame(
#'   Date = as.Date("2024-01-01") + sample(0:364, 200, replace = TRUE)
#' )
#'
#' PlotTimeDistribution(df, DateVariable = "Date")
#' df_Visits <- data.frame(elapsed = seq(0, 84, 7))
#' PlotTimeDistribution(df_Visits, "elapsed", time_unit = "days",
#'   display_unit = "weeks", orientation = "horizontal")
#' @export
#' @seealso [PlotSwimmerTransitions()],
#'   [PlotTimeSwimmer()],
#'   [SummarizeTransitions()]
PlotTimeDistribution <- function(data,
    DateVariable = "Date",
    Data = lifecycle::deprecated(), time_unit = NULL, display_unit = NULL,
    orientation = c("vertical", "horizontal")) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PlotTimeDistribution(Data)", "PlotTimeDistribution(data)")
    data <- Data
  }
  orientation <- match.arg(orientation)
  if (!is.data.frame(data) || !is.character(DateVariable) ||
      length(DateVariable) != 1L || !DateVariable %in% names(data)) {
    stop("DateVariable must name one column in data.")
  }
  values <- data[[DateVariable]]
  if (inherits(values, c("Date", "POSIXt"))) {
    if (!is.null(time_unit) || !is.null(display_unit)) {
      stop("Units apply only to numeric elapsed time.")
    }
    if (!requireNamespace("lubridate", quietly = TRUE)) {
      stop("Install lubridate to plot calendar dates.")
    }
    data$Year <- lubridate::decimal_date(values)
    axis_label <- "Year"
  } else if (is.numeric(values)) {
    days <- c(days = 1, weeks = 7, months = 30.4375, years = 365.25)
    for (unit in list(time_unit, display_unit)) {
      if (!is.null(unit) && (!is.character(unit) || length(unit) != 1L ||
                             !unit %in% names(days))) {
        stop("Use days, weeks, months or years for elapsed time units.")
      }
    }
    axis_label <- attr(values, "label", exact = TRUE)
    if (is.null(axis_label) || !isTRUE(nzchar(axis_label, keepNA = TRUE))) {
      axis_label <- DateVariable
    }
    data$Year <- as.numeric(values)
    if (!is.null(display_unit) && is.null(time_unit)) {
      stop("Supply time_unit before requesting display_unit.")
    }
    if (!is.null(time_unit)) {
      if (is.null(display_unit)) display_unit <- time_unit
      data$Year <- data$Year * (days[[time_unit]] / days[[display_unit]])
      if (is.null(attr(values, "label", exact = TRUE))) axis_label <- "Elapsed time"
      axis_label <- sub("\\s*[(]?(days|weeks|months|years)[)]?$", "", axis_label, ignore.case = TRUE)
      axis_label <- sub("^(days|weeks|months|years) ", "Time ", axis_label, ignore.case = TRUE)
      axis_label <- paste0(axis_label, " (", display_unit, ")")
    }
  } else {
    stop("Use Date, POSIXt or numeric elapsed time.")
  }

  pTimeline <- ggplot(data, aes(x = 1, y = Year)) +
    ggdist::stat_halfeye(adjust = 0.5, justification = -.2, .width = 0, point_color = NA) +
    geom_boxplot(width = 0.12) +
    ggdist::stat_dots(side = "left", justification = 1.1) +
    ggplot2::labs(y = axis_label) +
    theme_linedraw() +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
          axis.ticks.x = element_blank())
  if (orientation == "vertical") return(pTimeline + scale_y_reverse())
  pTimeline + ggplot2::coord_flip() +
    theme(axis.title.x = ggplot2::element_text(), axis.text.x = ggplot2::element_text(),
          axis.ticks.x = ggplot2::element_line(), axis.title.y = element_blank(),
          axis.text.y = element_blank(), axis.ticks.y = element_blank())
}
