#' Plot distributions by group
#'
#' Compare distributions of numeric variables across groups. Each group
#' appears on the x-axis with a separate box for each measurement.
#'
#' Variables can optionally be z-scored across all participants before plotting.
#' Reference lines can be automatically added for z-score or T-score style
#' interpretation, or omitted entirely for custom overlays. By default,
#' reference lines are only added automatically when `Scale = TRUE`.
#'
#' Variable labels are used by default when available from a codebook or from
#' variable label attributes.
#'
#' @param GroupLabel Deprecated. Use `group_label`.
#' @param Palette Deprecated. Use `palette`.
#' @param YLabel Deprecated. Use `y_label`.
#' @param BaseSize Deprecated. Use `base_size`.
#' @param data A data frame.
#' @param group_var Character string naming the group variable.
#' @param variables Character vector of variable names to plot.
#'   Ordered measurements use level ranks (1, 2, 3, ...).
#' @param codebook Optional codebook data frame with columns `Variable` and
#'   `Label`.
#' @param Scale Logical. If `TRUE`, variables are z-scored across all
#'   participants before plotting. Default is `FALSE`.
#' @param ScoreType Character. One of `"auto"`, `"z"`, `"t"`, or `"raw"`.
#'   Used for axis labeling and reference-line defaults.
#' @param ReferenceLines Character. One of `"auto"`, `"z"`, `"t"`, or
#'   `"none"`.
#'
#'   If `"auto"`, z-score reference lines are added only when `Scale = TRUE`.
#'
#'   If `"z"`, lines are added at `-1`, `-0.5`, `0`, `0.5`, and `1`.
#'
#'   If `"t"`, lines are added at `40`, `45`, `50`, `55`, and `60`.
#'
#'   If `"none"`, no reference lines are added so users can customize
#'   overlays manually using additional ggplot layers.
#' @param group_label Character. One of `"n_percent"`, `"n"`, or `"none"`.
#'
#'   `"n_percent"` adds group size and percent to the x-axis label.
#'
#'   `"n"` adds only sample size.
#'
#'   `"none"` uses only the group/value.
#' @param Relabel Logical. If `TRUE`, variable labels are used when available.
#'   Labels are pulled first from `Codebook`, then from variable label
#'   attributes. Default is `TRUE`.
#' @param FillTitle Character string used as the fill legend title. Default is
#'   `"Test"`.
#' @param palette Optional character vector of colors used for the fill scale.
#'   If `NULL`, a stable 20-color default palette is used. If more than 20
#'   variables are plotted, colors are interpolated from the default palette so
#'   the function does not fail.
#' @param y_label Optional y-axis label. If `NULL`, an appropriate label is
#'   chosen automatically from `Scale` and `ScoreType`.
#' @param BoxplotWidth Numeric width passed to
#'   `ggplot2::geom_boxplot()`. Default is `0.75`.
#' @param OutlierSize Numeric size of outlier points. Default is `0.8`.
#' @param base_size Base font size for the plot theme. Default is `14`.
#'
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly uses the displayed distribution and available summaries. Some custom layers may be omitted.
#'
#' @return A `ggplot` object.
#'
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' PlotGroupBoxplot(
#'   df_All, group_var = "Diagnosis",
#'   variables = c("tau", "p_tau", "IL_16", "Vitronectin", "Ab_42", "Creatine_Kinase_MB"),
#'   Scale = TRUE, FillTitle = "Biomarker", group_label = "none"
#' )
#'
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Variables \strong{Deprecated} (since 19.15.0). Use \code{variables} instead.
#' @param Codebook \strong{Deprecated} (since 19.15.0). Use \code{codebook} instead.
#' @details
#' Categorical input safeguards apply to `group_var`.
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
#' @seealso [AssemblePlots()],
#'   [PlotGroupHeatmap()],
#'   [PlotFeatureGroupComparisons()],
#'   [PlotFeatureHeatmap()]
PlotGroupBoxplot <- function(data,
    group_var,
    variables,
    codebook = NULL,
    Scale = FALSE,
    ScoreType = c("auto", "z", "t", "raw"),
    ReferenceLines = c("auto", "z", "t", "none"),
    group_label = c("n_percent", "n", "none"),
    Relabel = TRUE,
    FillTitle = "Test",
    palette = NULL,
    y_label = NULL,
    BoxplotWidth = 0.75,
    OutlierSize = 0.8,
    base_size = 14,
    Data = lifecycle::deprecated(),
    Variables = lifecycle::deprecated(),
    Codebook = lifecycle::deprecated(),
    GroupLabel = lifecycle::deprecated(),
    Palette = lifecycle::deprecated(),
    YLabel = lifecycle::deprecated(),
    BaseSize = lifecycle::deprecated()) {
  if (lifecycle::is_present(GroupLabel)) {
    if (!missing(group_label)) stop("Supply only one of GroupLabel and group_label.")
    lifecycle::deprecate_warn("23.0.0", "PlotGroupBoxplot(GroupLabel)", "PlotGroupBoxplot(group_label)")
    group_label <- GroupLabel
  }
  GroupLabel <- group_label
  if (lifecycle::is_present(Palette)) {
    if (!missing(palette)) stop("Supply only one of Palette and palette.")
    lifecycle::deprecate_warn("23.0.0", "PlotGroupBoxplot(Palette)", "PlotGroupBoxplot(palette)")
    palette <- Palette
  }
  Palette <- palette
  if (lifecycle::is_present(YLabel)) {
    if (!missing(y_label)) stop("Supply only one of YLabel and y_label.")
    lifecycle::deprecate_warn("23.0.0", "PlotGroupBoxplot(YLabel)", "PlotGroupBoxplot(y_label)")
    y_label <- YLabel
  }
  YLabel <- y_label
  if (lifecycle::is_present(BaseSize)) {
    if (!missing(base_size)) stop("Supply only one of BaseSize and base_size.")
    lifecycle::deprecate_warn("23.0.0", "PlotGroupBoxplot(BaseSize)", "PlotGroupBoxplot(base_size)")
    base_size <- BaseSize
  }
  BaseSize <- base_size
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PlotGroupBoxplot(Data)", "PlotGroupBoxplot(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(Variables)) {
    lifecycle::deprecate_warn("19.15.0", "PlotGroupBoxplot(Variables)", "PlotGroupBoxplot(variables)")
    variables <- Variables
  }
  if (!missing(variables)) Variables <- variables
  if (lifecycle::is_present(Codebook)) {
    lifecycle::deprecate_warn("19.15.0", "PlotGroupBoxplot(Codebook)", "PlotGroupBoxplot(codebook)")
    codebook <- Codebook
  }
  Codebook <- codebook


  ScoreType <- match.arg(ScoreType)
  ReferenceLines <- match.arg(ReferenceLines)
  GroupLabel <- match.arg(group_label)

  # Validate inputs

  if (!is.data.frame(Data)) {
    stop("Data must be a data frame.")
  }

  if (!is.character(group_var) || length(group_var) != 1) {
    stop("group_var must be a single character string.")
  }

  if (!group_var %in% names(Data)) {
    stop(
      "group_var was not found in Data. Expected column: ",
      group_var
    )
  }

  if (!is.character(Variables) || length(Variables) == 0) {
    stop("Variables must be a non-empty character vector.")
  }

  missing_vars <- setdiff(Variables, names(Data))

  if (length(missing_vars) > 0) {
    warning(
      "The following Variables were not found in Data and were removed: ",
      paste(missing_vars, collapse = ", "),
      call. = FALSE
    )
  }

  Variables <- intersect(Variables, names(Data))

  if (length(Variables) == 0) {
    stop("No valid Variables remain after checking against Data.")
  }

  Data <- .ScoreOrdinals(Data, Variables)
  numeric_vars <- Variables[vapply(Data[Variables], is.numeric, logical(1))]
  invalid_vars <- setdiff(Variables, numeric_vars)

  if (length(invalid_vars) > 0) {
    warning(
      "The following Variables were removed because they are not numeric: ",
      paste(invalid_vars, collapse = ", "),
      call. = FALSE
    )
  }

  Variables <- numeric_vars

  if (length(Variables) == 0) {
    stop("No numeric Variables remain after removing invalid variables.")
  }

  if (!is.null(Codebook)) {

    if (!is.data.frame(Codebook)) {
      stop("Codebook must be a data frame when supplied.")
    }

    required_codebook_cols <- c("Variable", "Label")
    missing_codebook_cols <- setdiff(required_codebook_cols, names(Codebook))

    if (length(missing_codebook_cols) > 0) {
      stop(
        "Codebook must contain columns Variable and Label. Missing: ",
        paste(missing_codebook_cols, collapse = ", ")
      )
    }
  }

  if (!is.logical(Scale) || length(Scale) != 1 || is.na(Scale)) {
    stop("Scale must be TRUE or FALSE.")
  }

  if (!is.logical(Relabel) || length(Relabel) != 1 || is.na(Relabel)) {
    stop("Relabel must be TRUE or FALSE.")
  }

  if (!is.character(FillTitle) || length(FillTitle) != 1) {
    stop("FillTitle must be a single character string.")
  }

  if (!is.null(Palette) && !is.character(Palette)) {
    stop("Palette must be NULL or a character vector of color values.")
  }

  if (!is.null(YLabel) && (!is.character(YLabel) || length(YLabel) != 1)) {
    stop("YLabel must be NULL or a single character string.")
  }

  if (!is.numeric(BoxplotWidth) ||
      length(BoxplotWidth) != 1 ||
      is.na(BoxplotWidth) ||
      BoxplotWidth <= 0) {
    stop("BoxplotWidth must be a single positive number.")
  }

  if (!is.numeric(OutlierSize) ||
      length(OutlierSize) != 1 ||
      is.na(OutlierSize) ||
      OutlierSize < 0) {
    stop("OutlierSize must be a single non-negative number.")
  }

  if (!is.numeric(BaseSize) ||
      length(BaseSize) != 1 ||
      is.na(BaseSize) ||
      BaseSize <= 0) {
    stop("BaseSize must be a single positive number.")
  }

  group_title <- unname(ScidrDisplayLabels(Data, group_var, Relabel))
  if (Relabel && !is.null(Codebook)) {
    label <- as.character(Codebook$Label[match(group_var, Codebook$Variable)])
    if (length(label) && !is.na(label) && nzchar(label)) group_title <- label
  }
  Data <- ScidrPrepareCategorical(Data, group_var, "group_var")

  # Prepare data

  plot_data <- Data %>%
    dplyr::select(dplyr::all_of(c(group_var, Variables))) %>%
    dplyr::mutate(
      .ClusterPlot = .data[[group_var]]
    ) %>%
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(Variables),
        ~ as.numeric(.x)
      )
    )

  if (Scale) {
    plot_data <- plot_data %>%
      dplyr::mutate(
        dplyr::across(
          dplyr::all_of(Variables),
          ~ as.numeric(scale(.x))
        )
      )
  }

  if (!is.factor(plot_data$.ClusterPlot)) {

    cluster_levels <- plot_data$.ClusterPlot %>%
      unique() %>%
      stats::na.omit() %>%
      sort()

    plot_data <- plot_data %>%
      dplyr::mutate(
        .ClusterPlot = factor(
          .data$.ClusterPlot,
          levels = cluster_levels
        )
      )
  }

  cluster_counts <- plot_data %>%
    dplyr::filter(!is.na(.data$.ClusterPlot)) %>%
    dplyr::count(.ClusterPlot, name = "n") %>%
    dplyr::mutate(
      Percent = 100 * .data$n / sum(.data$n),
      ClusterBase = as.character(.data$.ClusterPlot)
    )

  if (GroupLabel == "n_percent") {

    cluster_counts <- cluster_counts %>%
      dplyr::mutate(
        ClusterDisplay = paste0(
          .data$ClusterBase,
          " (n = ",
          .data$n,
          ", ",
          sprintf("%.0f", .data$Percent),
          "%)"
        )
      )

  } else if (GroupLabel == "n") {

    cluster_counts <- cluster_counts %>%
      dplyr::mutate(
        ClusterDisplay = paste0(
          .data$ClusterBase,
          " (n = ",
          .data$n,
          ")"
        )
      )

  } else {

    cluster_counts <- cluster_counts %>%
      dplyr::mutate(
        ClusterDisplay = .data$ClusterBase
      )
  }

  cluster_label_lookup <- stats::setNames(
    cluster_counts$ClusterDisplay,
    cluster_counts$ClusterBase
  )

  long_data <- plot_data %>%
    dplyr::select(dplyr::all_of(c(".ClusterPlot", Variables))) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(Variables),
      names_to = "Variable",
      values_to = "Score"
    ) %>%
    # Unassigned people and missing scores carry nothing to draw; dropping them
    # here keeps ggplot from warning about removed non-finite rows
    dplyr::filter(!is.na(.data$.ClusterPlot), is.finite(.data$Score))

  # Apply labels

  label_lookup <- stats::setNames(Variables, Variables)

  if (Relabel) {

    if (!is.null(Codebook)) {

      codebook_labels <- Codebook %>%
        dplyr::filter(.data$Variable %in% Variables) %>%
        dplyr::mutate(
          Label = dplyr::if_else(
            is.na(.data$Label) | .data$Label == "",
            .data$Variable,
            as.character(.data$Label)
          )
        ) %>%
        dplyr::select(dplyr::all_of(c("Variable", "Label")))

      label_lookup[codebook_labels$Variable] <- codebook_labels$Label
    }

    for (this_var in Variables) {

      if (label_lookup[[this_var]] == this_var) {

        attr_label <- attr(Data[[this_var]], "label", exact = TRUE)

        if (!is.null(attr_label) &&
            length(attr_label) == 1 &&
            !is.na(attr_label) &&
            attr_label != "") {

          label_lookup[[this_var]] <- as.character(attr_label)
        }
      }
    }
  }

  long_data <- long_data %>%
    dplyr::mutate(
      Label = unname(label_lookup[.data$Variable]),
      Label = factor(
        .data$Label,
        levels = unname(label_lookup[Variables])
      )
    )

  # Resolve score type

  if (ScoreType == "auto") {

    if (Scale) {

      ScoreType <- "z"

    } else {

      all_values <- long_data$Score

      value_mean <- mean(all_values, na.rm = TRUE)
      value_sd <- stats::sd(all_values, na.rm = TRUE)

      ScoreType <- dplyr::case_when(
        is.finite(value_mean) &&
          is.finite(value_sd) &&
          abs(value_mean) < 0.5 &&
          value_sd > 0.5 &&
          value_sd < 2 ~ "z",

        is.finite(value_mean) &&
          is.finite(value_sd) &&
          value_mean > 35 &&
          value_mean < 65 &&
          value_sd > 5 &&
          value_sd < 15 ~ "t",

        TRUE ~ "raw"
      )
    }
  }

  # Resolve reference lines

  if (ReferenceLines == "auto") {

    if (Scale) {
      ReferenceLines <- "z"
    } else {
      ReferenceLines <- "none"
    }
  }

  # Resolve y-axis label

  if (is.null(YLabel)) {

    YLabel <- dplyr::case_when(
      Scale ~ "Scaled score",
      ScoreType == "z" ~ "Z-score",
      ScoreType == "t" ~ "T-score",
      TRUE ~ "Score"
    )
  }

  # Resolve fill palette

  fill_levels <- levels(long_data$Label)
  n_fill_levels <- length(fill_levels)


  if (is.null(Palette)) {

    Palette <- .SciDataColorValues(n_fill_levels)

  } else {

    Palette <- rep(Palette, length.out = n_fill_levels)
  }

  names(Palette) <- fill_levels

  # Build plot

  p <- ggplot2::ggplot(
    long_data,
    ggplot2::aes(
      x = .data$.ClusterPlot,
      y = .data$Score,
      fill = .data$Label
    )
  ) +
    ggplot2::geom_boxplot(
      width = BoxplotWidth,
      outlier.size = OutlierSize,
      outlier.alpha = 0.8
    ) +
    ggplot2::scale_x_discrete(
      labels = cluster_label_lookup,
      drop = FALSE,
      na.translate = TRUE
    ) +
    ggplot2::scale_fill_manual(
      values = Palette,
      name = FillTitle
    ) +
    ggplot2::labs(
      x = group_title,
      y = YLabel
    ) +
    ggplot2::theme_bw(base_size = BaseSize) +
    ggplot2::theme(
      legend.position = "right",
      panel.grid.minor = ggplot2::element_line(
        linewidth = 0.2,
        color = "grey92"
      ),
      panel.grid.major = ggplot2::element_line(
        linewidth = 0.3,
        color = "grey88"
      ),
      axis.text.x = ggplot2::element_text(
        angle = 0,
        hjust = 0.5
      ),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.key.height = grid::unit(0.5, "cm")
    )

  # Add reference lines

  if (ReferenceLines == "z") {

    p <- p +
      ggplot2::geom_hline(
        yintercept = c(-0.5, 0.5),
        linetype = "dashed",
        linewidth = 0.45,
        color = "grey35"
      ) +
      ggplot2::geom_hline(
        yintercept = c(-1, 1),
        linetype = "dashed",
        linewidth = 0.8,
        color = "grey20"
      ) +
      ggplot2::geom_hline(
        yintercept = 0,
        linetype = "dotted",
        linewidth = 0.45,
        color = "grey50"
      )
  }

  if (ReferenceLines == "t") {

    p <- p +
      ggplot2::geom_hline(
        yintercept = c(45, 55),
        linetype = "dashed",
        linewidth = 0.45,
        color = "grey35"
      ) +
      ggplot2::geom_hline(
        yintercept = c(40, 60),
        linetype = "dashed",
        linewidth = 0.8,
        color = "grey20"
      ) +
      ggplot2::geom_hline(
        yintercept = 50,
        linetype = "dotted",
        linewidth = 0.45,
        color = "grey50"
      )
  }

  return(p)
}
