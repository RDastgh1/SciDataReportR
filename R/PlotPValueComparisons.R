#' Plot P-Value Comparisons
#'
#' Plot p-values or effect sizes from [MakeComparisonTable()]. By default,
#' outcomes with smaller p-values appear farther to the right.
#'
#' Use this function for two or more groups. With three or more groups,
#' each point summarizes the overall group comparison. Use [Plot2GroupStats()]
#' to compare two selected groups and return the table with the plot.
#'
#' @param continuity_correction Apply Yates' correction to two-by-two
#'   chi-squared p-values (default `FALSE`). This does not affect Cramer's V
#'   or Fisher's exact test. Use the same setting when comparing functions.
#' @param TreatOrdinalAs Use ordered levels as groups for outcomes by default.
#'   Use `"Continuous"` to analyze their ranks (1, 2, 3, ...), or `"Both"`
#'   to return separate categorical and rank results.
#' @param data A data frame or a completed [MakeComparisonTable()] result.
#'   For a saved comparison, specify only display options and the outcomes
#'   to plot. Selecting a subset retains the original adjusted p-values.
#' @param group_var Character string specifying the name of the column in
#'   `data` that contains the group labels.
#' @param variables Column names to compare. The default uses all columns except
#'   `group_var`. Select outcomes explicitly to keep IDs and administrative fields
#'   out of the tests.
#' @param VariableCategories A codebook with a `Variable` column, a vector named
#'   by variable, or a vector in the same order as the requested variables.
#' @param CategoryColumn Column in the codebook used to color the points.
#'   Defaults to `"Category"`. Use `"Subcategory"` for the biomarker examples.
#' @param Relabel Use attached variable labels on the y-axis and for significant
#'   points. Variables without labels retain their names.
#' @param alternative Hypothesis alternative for two-group tests. `"greater"`
#'   tests whether the second group factor level is greater than the first.
#'
#' @param x_axis Use `"logp"` for the negative log10 of the selected p-value
#'   or `"effect"` for the effect size. With two groups and continuous
#'   outcomes, use `"signed_logp"` or `"signed_effect"` to show direction.
#'   Positive values indicate higher values or ranks in the second factor level.
#' @param sort_by Keep the input order (`"none"`), put the smallest raw
#'   (`"p"`) or BH-adjusted (`"q"`) p-values first, or put the largest
#'   effect sizes first (`"effect"`).
#' @param max_missing Exclude outcomes with a proportion missing above
#'   this value, calculated among rows with a known group. Default is 1.
#' @param max_levels Maximum number of observed categories for a categorical
#'   outcome. The default (`Inf`) applies no limit.
#' @section Missing results:
#' The plot omits rows without a finite value for the selected axis or
#' p-value. Look in `Results` and `Metadata$Failed` for unavailable tests.
#' `Metadata$Adjustment` gives the original correction and family sizes.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A ggplot. Use `p$Results` for raw and BH-adjusted p-values,
#'   `p$Metadata` for analysis settings and `p$ComparisonTable` for the
#'   underlying table when comparisons were run.
#'
#' @importFrom dplyr select summarise_if
#' @importFrom ggplot2 ggplot geom_point scale_y_discrete xlab
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param GroupVariable \strong{Deprecated} (since 19.15.0). Use \code{group_var} instead.
#' @param Variables \strong{Deprecated} (since 19.15.0). Use \code{variables} instead.
#' @references
#' The group comparisons were inspired by `arsenal::tableby()`.
#' [MakeComparisonTable()] calculates the p-values shown in the plot.
#'
#' Heinzen E, Sinnwell J, Atkinson E, Gunderson T, Dougherty G (2021).
#' arsenal: An Arsenal of 'R' Functions for Large-Scale Statistical
#' Summaries. R package version 3.6.3. \doi{10.32614/CRAN.package.arsenal}
#'
#' @examples
#' comparison <- MakeComparisonTable(iris, "Species", names(iris)[1:4])
#' PlotPValueComparisons(comparison, variables = names(iris)[1:2], PVar = "PValueFDR")
#' library(dplyr)
#'
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' p <- PlotPValueComparisons(
#'   data = df_All, group_var = "Diagnosis",
#'   variables = c("Ferritin", "Adiponectin", "IL_6", "IL_8", "MMP7"),
#'   VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory",
#'   PVar = "PValueFDR"
#' )
#' p
#' p$Results %>% dplyr::select(Outcome, PValue, PValueFDR, Significant)
#'
#' PlotPValueComparisons(df_All, "Diagnosis", c("AXL", "Adiponectin"),
#'   x_axis = "signed_effect", sort_by = "effect", PVar = "PValueFDR")
#' @param IncludeTrendSymbol Logical; add a plus sign for `0.05 < p <= 0.10`.
#' @details
#' Set `PVar = "PValueFDR"` to use BH-adjusted p-values for point shapes,
#' labels and the log p-value axis. Adjustment includes all testable outcomes
#' retained after filtering. Effect sizes are unchanged by this setting.
#' Raw data use Cohen's d for two groups and Cohen's f for three or more.
#' Saved comparisons retain the original method, including rank-biserial
#' correlation for two-group Wilcoxon tests. Categorical outcomes use
#' Cramer's V. Use an unsigned axis to include results without a direction.
#' Check the measure before comparing effect sizes across outcomes.
#' Numeric outcomes with only two observed values are categorical.
#' To show very small p-values on a finite axis, the plot uses
#' `.Machine$double.xmin` as a lower bound. The table retains the original values.
#'
#' Categorical input safeguards apply to `group_var`.
#' Numeric columns are converted locally to factors, with a warning, only when
#' all observed values are finite whole-number codes and there are at most 10
#' distinct non-missing values. Other numeric inputs error: explicitly convert
#' the column to a factor first if categorical treatment is intended (for
#' example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values alone
#' do not establish categorical meaning. Factors, character columns, and logical
#' columns are accepted; more than 10 observed categories warn and continue.
#' Entirely missing columns produce unavailable statistical requests; unsupported types error. Caller data are unchanged,
#' and existing restrictions on the required number of groups still apply.
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#' @seealso [Plot2GroupStats()],
#'   [MakeComparisonTable()]
#' @param missing_threshold Deprecated. Use `max_missing`.
PlotPValueComparisons <- function(data,
    group_var,
    variables = NULL,
    VariableCategories = NULL,
    Relabel = TRUE,
    alternative = c("two.sided", "greater", "less"),
    IncludeTrendSymbol = FALSE,
    Data = lifecycle::deprecated(),
    GroupVariable = lifecycle::deprecated(),
    Variables = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue",
    x_axis = c("logp", "signed_logp", "effect", "signed_effect"),
    sort_by = c("none", "p", "q", "effect"),
    max_missing = 1,
    max_levels = Inf,
    missing_threshold = lifecycle::deprecated(),
    TreatOrdinalAs = "Categorical",
    continuity_correction = FALSE,
    CategoryColumn = "Category") {
  if (!is.logical(continuity_correction) || length(continuity_correction) != 1L || is.na(continuity_correction)) {
    stop("continuity_correction must be TRUE or FALSE.")
  }
  if (!missing(missing_threshold)) {
    if (!missing(max_missing)) stop("Supply only one of max_missing and missing_threshold.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "PlotPValueComparisons(missing_threshold)", "PlotPValueComparisons(max_missing)")
    max_missing <- missing_threshold
  }
  .ValidateProportion(max_missing, "max_missing", allow_zero = TRUE)


  .scidr_inference <- ScidrStartInference("PlotPValueComparisons", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PlotPValueComparisons(Data)", "PlotPValueComparisons(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(GroupVariable)) {
    lifecycle::deprecate_warn("19.15.0", "PlotPValueComparisons(GroupVariable)", "PlotPValueComparisons(group_var)")
    group_var <- GroupVariable
  }
  if (!missing(group_var)) GroupVariable <- group_var
  if (lifecycle::is_present(Variables)) {
    lifecycle::deprecate_warn("19.15.0", "PlotPValueComparisons(Variables)", "PlotPValueComparisons(variables)")
    variables <- Variables
  }
  Variables <- variables
  saved <- inherits(data, "gtsummary")
  alternative <- match.arg(alternative)
  x_axis <- match.arg(x_axis)
  sort_by <- match.arg(sort_by)
  signed <- x_axis %in% c("signed_logp", "signed_effect")
  plot_effect <- x_axis %in% c("effect", "signed_effect")
  need_effect <- plot_effect || sort_by == "effect"
  if (!is.numeric(max_levels) || length(max_levels) != 1L || is.na(max_levels) ||
      max_levels < 2 || max_levels != floor(max_levels)) {
    stop("max_levels must be an integer of at least 2 or Inf.")
  }

  if (saved) {
    if (any(c("alternative", "max_missing", "max_levels", "missing_threshold", "TreatOrdinalAs", "continuity_correction") %in%
        names(.scidr_inference$Call))) stop("Supply raw data to change the analysis or filters.")
    comparison_table <- Data
    if (!missing(group_var) && !identical(group_var, Data$Metadata$Arguments$group_var)) {
      stop("group_var differs from the saved comparison.")
    }
  } else {
    ScidrValidateVariable(Data, GroupVariable, "group_var")
    Data <- ScidrPrepareCategorical(Data, GroupVariable, "group_var")

    # Validate and prepare Variables
    if (is.null(Variables)) {
      Variables <- Data %>% dplyr::select(-dplyr::all_of(GroupVariable)) %>% colnames()
    }

    Variables <- ScidrValidateVariables(Data, Variables)
    if (GroupVariable %in% Variables) stop("Exclude group_var from variables.")
    TreatOrdinalAs <- match.arg(TreatOrdinalAs, c("Categorical", "Continuous", "Both"))
    if (TreatOrdinalAs == "Continuous") Data <- .ScoreOrdinals(Data, Variables)
    df_Data <- Data[!is.na(Data[[GroupVariable]]), c(GroupVariable, Variables), drop = FALSE]
    df_Data <- .RestoreComparisonLabels(df_Data, data)
    if (!nrow(df_Data)) return(ScidrFailRequestedInference("PlotPValueComparisons",
      "Grouping variable has no observed non-missing levels.", GroupVariable))
    group <- factor(df_Data[[GroupVariable]])
    if (signed && nlevels(group) != 2L) stop("Signed axes require exactly two observed groups.")
    if (nlevels(group) < 2L) return(ScidrFailRequestedInference("PlotPValueComparisons",
      "At least two observed groups are required.", GroupVariable))

    n_values <- vapply(df_Data[Variables], function(x) length(unique(x[!is.na(x)])), integer(1))
    continuous <- vapply(df_Data[Variables], is.numeric, logical(1)) & n_values > 2L
    missing_prop <- colMeans(is.na(df_Data[Variables]))
    keep <- n_values >= 2L & (continuous | n_values <= max_levels) & missing_prop <= max_missing
    for (v in Variables[!keep]) {
      reason <- if (missing_prop[v] > max_missing) "Excluded by max_missing." else
        if (n_values[v] < 2L) "Fewer than two observed values." else "Excluded by max_levels."
      ScidrRecordInferenceFailure(v, GroupVariable, reason, sum(!is.na(df_Data[[v]])), "filtering")
    }
    vars_keep <- Variables[keep]
    if (!length(vars_keep)) return(ggplot2::ggplot() + ggplot2::theme_void())

    comparison_table <- MakeComparisonTable(
      data = df_Data,
      group_var = GroupVariable,
      continuity_correction = continuity_correction,
      variables = vars_keep,
      AddEffectSize = need_effect,
      addQ = TRUE,
      alternative = alternative,
      suppress_warnings = TRUE,
      TreatOrdinalAs = TreatOrdinalAs,
      Relabel = Relabel
    )
  }
  display_source <- .ComparisonPlotData(comparison_table, if (saved) Variables,
    signed, need_effect)
  df_Main <- display_source$Results
  if (is.null(Variables)) Variables <- df_Main$Outcome
  pvaltable <- tibble::tibble(Variable = df_Main$Outcome, p.value = df_Main$PValue,
    p.adj = df_Main$PValueFDR, effect_size = df_Main$effect_size, ES_Method = df_Main$ES_Method)

  # Calculate log-transformed p-values and significance levels
  selected <- df_Main[[PVar]]
  pvaltable$label_point <- is.finite(selected) & selected < Pthresh
  pvaltable$logp <- -log10(pmax(selected, .Machine$double.xmin))
  pvaltable$Sig <- ScidrPValueStars(
    selected, Pthresh = Pthresh,
    IncludeTrendSymbol = IncludeTrendSymbol
  )
  pvaltable$Sig <- factor(pvaltable$Sig, levels = c("ns", "+", "*", "**", "***", "****"))

  pvaltable$VarLabel <- if (Relabel) df_Main$OutcomeLabel else df_Main$Outcome
  if (!is.null(VariableCategories)) {
    pvaltable$Category <- unname(ScidrVariableCategories(
      VariableCategories, CategoryColumn, Variables, pvaltable$Variable))
  }
  axis_label <- if (PVar == "PValue") "-log10(p-value)" else "-log10(BH-adjusted p-value)"
  pvaltable$xvar <- pvaltable$logp
  if (plot_effect) {
    pvaltable$xvar <- pvaltable$effect_size
    methods <- unique(pvaltable$ES_Method[is.finite(pvaltable$xvar)])
    if (!length(methods)) stop("No effect sizes available. Check the comparison table.")
    axis_label <- if (length(methods) == 1L) methods else "Effect size"
    if (length(methods) > 1L) {
      pvaltable$VarLabel <- paste0(pvaltable$VarLabel, " (", pvaltable$ES_Method, ")")
    }
  }
  if (signed) {
    pvaltable$direction <- sign(df_Main$signed_effect_size)
    pvaltable$xvar <- if (plot_effect) df_Main$signed_effect_size else pvaltable$logp * pvaltable$direction
    axis_label <- paste0("Signed ", gsub("|", "", axis_label, fixed = TRUE),
      " (", display_source$Groups[2], " minus ", display_source$Groups[1], ")")
  }
  pvaltable <- pvaltable[is.finite(pvaltable$xvar) & is.finite(selected), , drop = FALSE]
  ordering <- switch(sort_by,
    none = match(pvaltable$Variable, Variables),
    p = pvaltable$p.value,
    q = pvaltable$p.adj,
    effect = -pvaltable$effect_size
  )
  pvaltable <- pvaltable[order(ordering), , drop = FALSE]

  # Generate the plot
  if (is.null(VariableCategories)) {
    p <- pvaltable %>% ggplot(aes(y = Variable, x = .data$xvar,
      text = FormatPlotTooltip(Variable = .data$VarLabel, Method = .data$ES_Method,
        Effect = .data$effect_size, p = .data$p.value, FDR = .data$p.adj), shape = Sig))
  } else {
    p <- pvaltable %>% ggplot(aes(y = Variable, x = .data$xvar,
      text = FormatPlotTooltip(Variable = .data$VarLabel, Method = .data$ES_Method,
        Effect = .data$effect_size, p = .data$p.value, FDR = .data$p.adj), color = Category, shape = Sig))
  }

  if (signed) p <- p + ggplot2::geom_vline(xintercept = 0, colour = "grey60")
  # Add points, text labels for significant variables, and customize scales
  p <- p +
    geom_point() +
    ggrepel::geom_text_repel(data = pvaltable[pvaltable$label_point, , drop = FALSE],
                             aes(label = .data$VarLabel)) +
    scale_y_discrete(limits = rev(pvaltable$Variable),
                     labels = stats::setNames(pvaltable$VarLabel, pvaltable$Variable)) +
    xlab(axis_label) +
    scale_shape_manual(values = c("ns" = 21, "+" = 3, "*" = 16, "**" = 17, "***" = 15, "****" = 18),
                       breaks = c("ns", "+", "*", "**", "***", "****"), drop = FALSE)

  # Colour is only mapped when categories were supplied.
  if (!is.null(VariableCategories)) {
    p <- p + ggplot2::scale_colour_manual(values = ScidrCategoryColors(pvaltable$Category, VariableCategories, CategoryColumn))
  }

  p$ComparisonTable <- comparison_table
  return(p)
}
