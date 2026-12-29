#' Plot Continuous Distributions
#'
#' Inspect the distribution of each continuous variable before comparing groups.
#' Each panel combines individual observations, a boxplot and a half violin. Use
#' `Fill` to show groups and `FacetLabelStyle = "label_only"` to display the labels
#' attached by `RevalueData()`.
#'
#' @param data A data frame containing the variables to be plotted.
#' @param variables Character vector of column names to plot.
#' @param Fill Optional column name for grouping.
#' @param Relabel Logical; use variable labels when available.
#' @param FacetLabelStyle One of "auto" (default: the label when the variable
#'   has one, otherwise the name), "both", "label_only", "variable_only".
#'   Variables with the same label also show their names to keep panels separate.
#' @param ncol Number of columns in the facet grid.
#' @param TreatOrdinalAs How ordinal variables are handled. `"Continuous"`
#' includes their numeric score; `"Exclude"` omits them. `"Both"` is not
#' meaningful for this plot and errors.
#' @param Ordinal TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered factors.
#'
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' For raincloud plots, ggiraph keeps the violin and boxplot while showing
#' the observed value and variable mean on each point.
#'
#' @return A ggplot object.
#' @param DataFrame \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Variables \strong{Deprecated} (since 19.15.0). Use \code{variables} instead.
#'
#' @references
#' Raincloud plots use `ggrain::geom_rain()`.
#'
#' Allen M, Poggiali D, Whitaker K, Marshall TR, van Langen J, Kievit RA
#' (2021). Raincloud plots: a multi-platform tool for robust data
#' visualization. Wellcome Open Research, 4(63).
#' \doi{10.12688/wellcomeopenres.15191.2}
#'
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' PlotContinuousDistributions(
#'   data = df_All, variables = c("AXL", "Adiponectin"),
#'   Fill = "Diagnosis", FacetLabelStyle = "label_only"
#' )
#'
#' @details
#' Categorical input safeguards apply to `Fill`.
#' Numeric columns are converted locally to factors, with a warning, only when
#' all observed values are finite whole-number codes and there are at most 10
#' distinct non-missing values. Other numeric inputs error: explicitly convert
#' the column to a factor first if categorical treatment is intended (for
#' example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values alone
#' do not establish categorical meaning. Factors, character columns, and logical
#' columns are accepted; more than 10 observed categories warn and continue.
#' Entirely missing or unsupported columns error. Caller data are unchanged,
#' and existing restrictions on the required number of groups still apply.
#' @export
#' @seealso [IQROutliers()],
#'   [Winsorize()],
#'   [PlotSplitViolin()],
#'   [PlotGroupBoxplot()]
PlotContinuousDistributions <- function(data,
    variables = NULL,
    Fill = NULL,
    Relabel = TRUE,
    FacetLabelStyle = c("auto", "both", "label_only", "variable_only"),
    ncol = 3,
    Ordinal = NULL,
    TreatOrdinalAs = "Categorical",
    DataFrame = lifecycle::deprecated(),
    Variables = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "PlotContinuousDistributions(DataFrame)", "PlotContinuousDistributions(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data
  if (lifecycle::is_present(Variables)) {
    lifecycle::deprecate_warn("19.15.0", "PlotContinuousDistributions(Variables)", "PlotContinuousDistributions(variables)")
    variables <- Variables
  }
  Variables <- variables

  if (!is.null(Ordinal)) {
    TreatOrdinalAs <- .OrdinalMode(Ordinal, if (!missing(TreatOrdinalAs)) TreatOrdinalAs,
      c("Continuous", "Exclude"))
  }
  TreatOrdinalAs <- match.arg(TreatOrdinalAs, c("Categorical", "Continuous", "Both", "Exclude"))
  if (TreatOrdinalAs %in% c("Categorical", "Both")) {
    if (TreatOrdinalAs == "Both") {
      stop("TreatOrdinalAs = 'Both' is not meaningful for PlotContinuousDistributions().", call. = FALSE)
    }
    TreatOrdinalAs <- "Exclude"
  }


  FacetLabelStyle <- match.arg(FacetLabelStyle)

  ScidrValidateVariable(DataFrame, Fill, "Fill", allow_null = TRUE)
  DataFrame <- ScidrPrepareCategorical(DataFrame, Fill, "Fill")
  if (!is.null(Fill) && Fill %in% Variables) {
    stop("`Fill` must not also be included in `variables`.", call. = FALSE)
  }

  # Select Variables
  if (is.null(Variables)) {
    Variables <- GetNumVars(DataFrame, Ordinal = FALSE)
    if (TreatOrdinalAs == "Continuous") Variables <- GetNumVars(DataFrame, Ordinal = TRUE)
  }

  Variables <- setdiff(Variables, Fill)

  ordinal <- ConvertOrdinalToNumeric(
    DataFrame, Variables, TreatOrdinalAs = TreatOrdinalAs,
    Relabel = Relabel, ReturnMetadata = TRUE
  )
  DataFrame <- ordinal$data
  Variables <- ordinal$variables

  # Build facet labels
  facetlabels <- .CreateFacetLabels(DataFrame, Variables, Relabel, FacetLabelStyle)

  # Pivot Longer
  long_vars <- c(Variables, Fill)

  ContData  <- DataFrame %>%
    dplyr::select(dplyr::all_of(long_vars)) %>%
    # Labelled numeric columns can carry different variable labels, which
    # vctrs correctly refuses to combine in pivot_longer(). Plot values are
    # numeric; labels have already been captured above for the facet text.
    dplyr::mutate(dplyr::across(dplyr::all_of(Variables), as.numeric)) %>%
    tidyr::pivot_longer(cols = dplyr::all_of(Variables)) %>%
    dplyr::group_by(name) %>%
    dplyr::mutate(Mean = mean(value, na.rm = TRUE)) %>%
    dplyr::ungroup()

  ContData$name <- factor(
    ContData$name,
    levels = Variables,
    labels = facetlabels
  )

  # Fill handling
  if (is.null(Fill)) {
    ContData[[".fill_const"]] <- "1"
    fill_var <- ".fill_const"
    legend   <- FALSE
  } else {
    fill_var <- Fill
    legend   <- TRUE
  }

  # Plot
  p <- ggplot2::ggplot(
    ContData,
    ggplot2::aes(
      y = value,
      x = 1,
      fill   = .data[[fill_var]],
      colour = .data[[fill_var]]
    )
  ) +
    ggrain::geom_rain(alpha = 0.5) +
    ggplot2::theme_bw() +
    ggplot2::coord_flip() +
    ggplot2::facet_wrap(~ name, scales = "free", ncol = ncol) +
    ggplot2::theme(axis.title.y = ggplot2::element_blank())

  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, c("GeomPoint", "GeomPointSorted"))) {
      if (is.null(p$layers[[i]]$mapping)) p$layers[[i]]$mapping <- ggplot2::aes()
      p$layers[[i]]$mapping$text <- ggplot2::aes(text = FormatPlotTooltip(
        Variable = .data$name, Group = if (legend) .data[[fill_var]],
        Value = .data$value, Mean = .data$Mean))$text
    }
  }

  # Legend handling. With no grouping there is a single series, which keeps its
  # own fixed colour; with a Fill grouping the groups take the package palette.
  if (!legend) {
    p <- p +
      ggplot2::guides(fill = "none", colour = "none") +
      ggplot2::scale_fill_manual(values = "#6EC259") +
      ggplot2::scale_colour_manual(values = "#6EC259")
  } else {
    fill_label <- ScidrDisplayLabels(DataFrame, Fill, Relabel)[[Fill]]
    p <- p + .SciDataFillScale(name = fill_label) + .SciDataColourScale(name = fill_label)
  }

  return(p)
}
