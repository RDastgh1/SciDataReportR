#' Plot Z-score group differences with statistical significance
#'
#' Compare group means across outcomes measured in different units. Each outcome is
#' standardized across all observed groups for display. Tests use the original
#' values.
#'
#' @param data A data frame containing the data to be analyzed.
#' @param TargetVar A string specifying the column name of the grouping variable.
#' @param variables A vector of strings specifying the column names of the variables to be analyzed.
#' @param VariableCategories A codebook with a `Variable` column, a vector named
#'   by variable, or a vector in the same order as the requested variables.
#' @param CategoryColumn Column in the codebook used to color the points.
#'   Defaults to `"Category"`. Use `"Subcategory"` for the biomarker examples.
#' @param Relabel Logical; if TRUE, variables will be relabeled using their labels from the data frame.
#' @param sort Logical; if TRUE, variables will be sorted by category and p-value.
#' @param RemoveXAxisLabels Hide the individual variable labels on the x-axis.
#'   The axis has no title in either setting. For large panels, use
#'   `plotly::ggplotly(p_Zscore, tooltip = "text")` on the returned plot
#'   to see each label, group, sample size and mean on hover.
#' @param TreatOrdinalAs How ordinal variables are handled. This numeric plot
#'   accepts `"Continuous"` or `"Exclude"`.
#' @param Ordinal TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered factors.
#' @param Parametric Logical; if TRUE, Welch tests (t-test/ANOVA) will be used; otherwise, non-parametric tests (Wilcoxon/Kruskal-Wallis) will be used.
#' @param alternative Hypothesis alternative for two-group tests. `"greater"`
#' tests whether the second group factor level is greater than the first.
#' @param SigP_YCoord Numeric; the y-coordinate for marking significant p-values.
#' @param SigFDR_YCoord Numeric; the y-coordinate for marking significant FDR-adjusted p-values.
#' @details Each outcome uses finite observations with known groups. Tests use
#'   original values and the plot uses pooled Z-scores. Two observed groups
#'   use the shared pairwise engine. Larger comparisons use Welch ANOVA or
#'   Kruskal-Wallis. Singleton groups have no standard error. Failed tests
#'   retain a reason.
#' @param PVar With `"PValue"` (the default), blue stars mark raw p-values
#'   below `Pthresh`. Green stars mark p-values below the same threshold after
#'   Benjamini-Hochberg correction across testable outcomes. A biomarker can
#'   have both stars. Use `"PValueFDR"` to show only the green stars.
#'
#' @return A ggplot showing mean Z-scores by group. Use `p$Results` to check sample
#' sizes, p-values and failed tests. `p$Metadata` records the analysis settings. A
#' group with one observation has no estimated standard error.
#'
#' @importFrom ggplot2 ggplot aes geom_line geom_point theme_minimal labs
#' @importFrom dplyr filter mutate group_by summarise
#' @importFrom tidyr pivot_longer
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Variables \strong{Deprecated} (since 19.15.0). Use \code{variables} instead.
#'
#' @references
#' Two-group comparisons use `stats::t.test()` or `stats::wilcox.test()`.
#' With more groups, the tests use `stats::oneway.test()` or
#' `stats::kruskal.test()`.
#'
#' R Core Team (2026). R: A Language and Environment for Statistical
#' Computing. R Foundation for Statistical Computing, Vienna, Austria.
#'
#' @examples
#' library(dplyr)
#'
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' p <- PlotZScore(
#'   data = df_All, TargetVar = "Diagnosis",
#'   variables = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
#'                     "Adiponectin", "Leptin", "Fibrinogen", "MMP7"),
#'   VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory",
#'   RemoveXAxisLabels = FALSE
#' )
#' p
#' # In an interactive session, hover over each group mean to check its SE and N.
#' if (interactive() && requireNamespace("plotly", quietly = TRUE)) {
#'   plotly::ggplotly(p, tooltip = "text")
#' }
#' p$Results %>% dplyr::select(Outcome, N, PValue, PValueFDR)
#'
#' @details
#' Categorical input safeguards apply to `TargetVar`.
#' Numeric columns are converted locally to factors, with a warning, only when
#' all observed values are finite whole-number codes and there are at most 10
#' distinct non-missing values. Other numeric inputs error: explicitly convert
#' the column to a factor first if categorical treatment is intended (for
#' example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values alone
#' do not establish categorical meaning. Factors, character columns, and logical
#' columns are accepted; more than 10 observed categories warn and continue.
#' Entirely missing columns produce unavailable statistical requests; unsupported types error. Caller data are unchanged,
#' and existing restrictions on the required number of groups still apply.
#' @section Interactive visualization:
#' For a single returned ggplot named `p`, use `SciDataReportR::MakeInteractive(p)`
#' to inspect group means, standard errors and p-values.
#' Plotly supports zooming and inspection of individual marks.
#' For direct Plotly conversion use `plotly::ggplotly(p, tooltip = "text")`.
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#' @seealso [See full example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html)
#' @seealso [PlotBetaProfile()] to plot standardized regression coefficients for
#'   a continuous outcome, [MScore_CreateObject()],
#'   [ZScore_CreateObject()],
#'   [ZScore_Project()]
PlotZScore <- function(data,
    TargetVar,
    variables,
    VariableCategories = NULL,
    Relabel = TRUE,
    sort = TRUE,
    RemoveXAxisLabels = TRUE,
    Ordinal = NULL,
    TreatOrdinalAs = "Continuous",
    Parametric = TRUE,
    alternative = c("two.sided", "greater", "less"),
    SigP_YCoord = 1.5,
    SigFDR_YCoord = 1.6,
    Data = lifecycle::deprecated(),
    Variables = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue",
    CategoryColumn = "Category") {
  .scidr_inference <- ScidrStartInference("PlotZScore", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PlotZScore(Data)", "PlotZScore(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(Variables)) {
    lifecycle::deprecate_warn("19.15.0", "PlotZScore(Variables)", "PlotZScore(variables)")
    variables <- Variables
  }
  if (!missing(variables)) Variables <- variables

  if (!is.null(Ordinal)) {
    TreatOrdinalAs <- .OrdinalMode(Ordinal, if (!missing(TreatOrdinalAs)) TreatOrdinalAs,
      c("Continuous", "Exclude"))
  }
  TreatOrdinalAs <- match.arg(TreatOrdinalAs, c("Categorical", "Continuous", "Both", "Exclude"))
  alternative <- match.arg(alternative)
  if (!TreatOrdinalAs %in% c("Continuous", "Exclude")) {
    stop("PlotZScore() requires TreatOrdinalAs = 'Continuous' or 'Exclude'.", call. = FALSE)
  }
  vars_requested <- Variables
  ordinal <- ConvertOrdinalToNumeric(
    Data, Variables, TreatOrdinalAs = TreatOrdinalAs,
    Relabel = Relabel, ReturnMetadata = TRUE
  )
  Data <- ordinal$data
  Variables <- ordinal$variables

  Data <- ScidrPrepareCategorical(Data, TargetVar, "TargetVar")
  if (!length(Variables)) return(ggplot2::ggplot() + ggplot2::theme_void())
  if (anyDuplicated(Variables) || TargetVar %in% Variables ||
      !all(vapply(Data[Variables], is.numeric, logical(1)))) {
    stop("Supply distinct numeric outcomes separate from TargetVar.", call. = FALSE)
  }
  group <- droplevels(as.factor(Data[[TargetVar]]))
  n_groups <- nlevels(group)
  if (alternative != "two.sided" && n_groups > 2L) {
    warning("One-sided tests require two groups. Using two-sided or global tests.", call. = FALSE)
    alternative <- "two.sided"
  }

  CompareOutcome <- function(variable) {
    x <- Data[[variable]]
    keep <- is.finite(x) & !is.na(group)
    g <- droplevels(group[keep])
    y <- x[keep]
    k <- nlevels(g)
    test <- NA_character_
    reason <- NA_character_
    p <- NA_real_
    if (k < 2L) {
      reason <- "Fewer than two observed groups"
    } else if (length(unique(y)) < 2L) {
      reason <- "Constant outcome"
    } else if (k == 2L) {
      pair <- ComparisonPairs(data.frame(value = y, Group = g), "value", "Group",
                              NULL, list(rev(levels(g))), Parametric, alternative, "HC3")$Results
      test <- pair$Test
      p <- pair$PValue
      if (!is.finite(p)) reason <- pair$Reason
    } else {
      test <- if (Parametric) "Welch ANOVA" else "Kruskal-Wallis"
      result <- tryCatch({
        if (Parametric) stats::oneway.test(unclass(y ~ g), data = data.frame(y, g)) else stats::kruskal.test(y, g)
      }, error = function(e) e)
      if (inherits(result, "error")) {
        reason <- conditionMessage(result)
      } else if (!is.finite(result$p.value)) {
        reason <- "Undefined omnibus statistic. Check within-group variation."
      } else {
        p <- result$p.value
      }
    }
    df_Test <- tibble::tibble(variable = variable, Predictor = TargetVar, Test = test,
                              N = length(y), NGroups = k, GroupsUsed = paste(levels(g), collapse = ", "),
                              p = p, Status = if (is.finite(p)) "ok" else "failed", Reason = reason)
    z <- if (length(unique(y)) > 1L) as.numeric(scale(y)) else rep(NA_real_, length(y))
    df_Summary <- tibble::tibble(Group = g, value = z) %>%
      dplyr::group_by(Group) %>%
      dplyr::summarise(mean = mean(value), std = stats::sd(value), n = dplyr::n(),
                       stderror = .data$std / sqrt(.data$n), .groups = "drop")
    df_Summary$variable <- rep(variable, nrow(df_Summary))
    list(test = df_Test, summary = df_Summary)
  }

  comparisons <- lapply(Variables, CompareOutcome)
  stat.test <- dplyr::bind_rows(lapply(comparisons, "[[", "test"))
  stat.test$p.adj <- stats::p.adjust(stat.test$p, method = "BH")
  stat.test$Label <- make.unique(unname(ScidrDisplayLabels(Data, Variables, Relabel)))
  stat.test$Category <- unname(ScidrVariableCategories(
    VariableCategories, CategoryColumn, vars_requested, Variables))
  stat.test$Category[is.na(stat.test$Category)] <- "Unknown"
  GroupMeans <- dplyr::bind_rows(lapply(comparisons, "[[", "summary"))
  if (!nrow(GroupMeans)) return(ggplot2::ggplot() + ggplot2::theme_void())
  GroupMeans$Group <- factor(GroupMeans$Group, levels = levels(group))
  idx <- match(GroupMeans$variable, stat.test$variable)
  GroupMeans$pval <- stat.test$p[idx]
  GroupMeans$FDRpval <- stat.test$p.adj[idx]
  GroupMeans$Label <- stat.test$Label[idx]
  GroupMeans$Category <- stat.test$Category[idx]
  GroupMeans <- as.data.frame(GroupMeans)
  if (sort) {
    GroupMeans <- GroupMeans[order(GroupMeans$Category, GroupMeans$pval), ]
    GroupMeans$variable <- factor(GroupMeans$variable, levels = unique(GroupMeans$variable))
    GroupMeans$Label <- factor(GroupMeans$Label, levels = unique(GroupMeans$Label))
  }else {
    GroupMeans$variable <- factor(GroupMeans$variable, levels = unique(GroupMeans$variable))
    GroupMeans$Label <- factor(GroupMeans$Label, levels = unique(GroupMeans$Label))
  }
  pvaldata <- stat.test[match(levels(GroupMeans$variable), stat.test$variable), ]
  pvaldata$Label <- factor(pvaldata$Label, levels = levels(GroupMeans$Label))
  pvaldata$pvalline <- ifelse(pvaldata$p < Pthresh, SigP_YCoord, NA_real_)
  pvaldata$FDRline <- ifelse(pvaldata$p.adj < Pthresh, SigFDR_YCoord, NA_real_)
  pvaldata$Text <- paste0(
    "<b>", ScidrHoverEscape(pvaldata$Label), "</b>",
    ScidrHoverField("Category", pvaldata$Category),
    ScidrHoverField("p", pvaldata$p, TRUE),
    ScidrHoverField("FDR (BH)", pvaldata$p.adj, TRUE)
  )
  GroupMeans$Text <- paste0(
    pvaldata$Text[match(GroupMeans$variable, pvaldata$variable)],
    ScidrHoverField("Group", GroupMeans$Group), "<br>N: ", GroupMeans$n,
    "<br>Mean Z-score: ", signif(GroupMeans$mean, 3),
    ScidrHoverField("SE", GroupMeans$stderror)
  )
  pZ <- GroupMeans %>% ggplot(aes(x = Label, text = Text)) +
    geom_point(aes(y = mean, shape = Group, color = Category), na.rm = TRUE) +
    geom_errorbar(aes(ymin = mean - stderror, ymax = mean +
                        stderror, color = Category), alpha = 0.5, na.rm = TRUE) + theme_minimal() +
    ggplot2::scale_colour_manual(values = ScidrCategoryColors(GroupMeans$Category, VariableCategories, CategoryColumn))
  if (.scidr_inference$PVar %in% c("PValue", "p", "P", "p.value")) {
    pZ <- pZ + geom_point(data = pvaldata, aes(y = pvalline), shape = 8,
                          color = "#0066FF", na.rm = TRUE)
  }
  pZ <- pZ +
    geom_point(data = pvaldata, aes(y = FDRline), shape = 8,
               color = "#00CC44", na.rm = TRUE) +
    ggplot2::expand_limits(y = c(-2, 2)) + ggplot2::labs(x = NULL, y = "Z-Score")
  if (RemoveXAxisLabels) {
    pZ <- pZ + theme(axis.text.x = element_blank())
  }
  else {
    pZ <- pZ + theme(axis.text.x = element_text(angle = 45,
                                                vjust = 1, hjust = 1))
  }
  attr(pZ, "comparison") <- list(
    Alternative = alternative,
    Contrast = if (n_groups == 2) .ScidrDirectionLabel(group, alternative) else NA_character_,
    PValueTable = pvaldata
  )
  return(pZ)
}

#' @noRd
#' @export
CreateZScorePlot <- function(...) {
  lifecycle::deprecate_warn("22.0.0", "CreateZScorePlot()", "PlotZScore()")
  PlotZScore(...)
}
