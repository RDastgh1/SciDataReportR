
#' Create Statistics Table
#'
#' Generate a table of statistics including means, standard deviations, counts, and p-values.
#'
#' @param continuity_correction Apply Yates' correction to two-by-two
#'   chi-squared p-values (default `FALSE`). This does not affect Cramer's V
#'   or Fisher's exact test. Use the same setting when comparing functions.
#' @param TreatOrdinalAs Compare ordered measurements as groups or use `"Continuous"` for their level ranks.
#' @param data The data frame containing the variables of interest.
#' @param TargetVar The target variable for which statistics will be calculated.
#' @param alternative Hypothesis alternative for two-group tests. `"greater"`
#' tests whether the second target-factor level is greater than the first.
#' @return An HTML table. Use `$Results` for unrounded statistics and
#'   `$Metadata` for the analysis settings. The highlighted p-values use
#'   `PVar` and `Pthresh`. Only the main row of each variable has a p-value.
#' @importFrom dplyr mutate rename
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @examples
#' \donttest{
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' df_Labelled <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' df_Statistics <- df_Labelled[, c("Diagnosis", "age", "AXL", "Ab_42", "p_tau")]
#'
#' # Group means (SD), missing counts, and a p-value for every variable
#' statistics_table <- CreateStatisticsTable(
#'   data = df_Statistics,
#'   TargetVar = "Diagnosis"
#' )
#'
#' # The returned kableExtra table prints directly in Quarto, R Markdown, and
#' # the reference page. Do not wrap it in `browsable()` a second time.
#' statistics_table
#' }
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
#' @export

#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#'
#' @references
#' `arsenal::tableby()` supplies descriptive summaries. [MakeComparisonTable()]
#' calculates the p-values. `kableExtra` formats the HTML table.
#'
#' Heinzen E, Sinnwell J, Atkinson E, Gunderson T, Dougherty G (2021).
#' arsenal: An Arsenal of 'R' Functions for Large-Scale Statistical
#' Summaries. R package version 3.6.3. \doi{10.32614/CRAN.package.arsenal}
#'
#' Zhu H (2024). kableExtra: Construct Complex Table with 'kable' and Pipe
#' Syntax. R package version 1.4.0. \doi{10.32614/CRAN.package.kableExtra}
#'
#' @seealso [CreateSummaryTable()],
#'   [MakeTable1()],
#'   [MakeComparisonTable()]
CreateStatisticsTable <- function(data,
    TargetVar,
    alternative = c("two.sided", "greater", "less"),
    Data = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue",
    TreatOrdinalAs = "Categorical",
    continuity_correction = FALSE) {
  if (!is.logical(continuity_correction) || length(continuity_correction) != 1L || is.na(continuity_correction)) {
    stop("continuity_correction must be TRUE or FALSE.")
  }
  TreatOrdinalAs <- match.arg(TreatOrdinalAs, c("Categorical", "Continuous"))
  .scidr_inference <- ScidrStartInference("CreateStatisticsTable", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "CreateStatisticsTable(Data)", "CreateStatisticsTable(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  alternative <- match.arg(alternative)

  Data <- ScidrPrepareCategorical(Data, TargetVar, "TargetVar")

  for (pkg in c("arsenal", "htmltools", "kableExtra")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(
        "Package '", pkg, "' is required by CreateStatisticsTable(). ",
        "Install it with install.packages('", pkg, "')."
      )
    }
  }

  vars_Statistics <- setdiff(names(Data), TargetVar)
  if (TreatOrdinalAs == "Continuous") Data <- .ScoreOrdinals(Data, vars_Statistics)
  if (!length(unique(stats::na.omit(Data[[TargetVar]]))) ||
      !any(vapply(Data[vars_Statistics], function(x) length(unique(stats::na.omit(x))) > 1L, logical(1)))) {
    return(kableExtra::kbl(data.frame(Variable = character(), p_value = double()), format = "html"))
  }

  # Give arsenal a unique key for each variable, even when labels are identical.
  keys <- stats::setNames(paste0("scidr", seq_along(vars_Statistics)), vars_Statistics)
  tab1 <- arsenal::tableby(stats::as.formula(paste(ScidrQuoteFormulaNames(TargetVar), "~ .")),
    data = Data, test = FALSE, digits.pct = 1, digits.count = 1, numeric.stats = c("Nmiss2", "meansd"))
  df_Summary <- as.data.frame(summary(tab1, text = TRUE, labelTranslations = as.list(keys)))
  names(df_Summary)[1] <- "Variable"
  index <- match(df_Summary$Variable, keys)
  main <- !is.na(index)
  labels <- ScidrDisplayLabels(Data, vars_Statistics)
  df_Summary$Variable[main] <- labels[index[main]]

  comparison_table <- MakeComparisonTable(
    data = Data,
    group_var = TargetVar,
    variables = vars_Statistics,
    continuity_correction = continuity_correction,
    alternative = alternative,
    suppress_warnings = TRUE
  )
  display_source <- .ComparisonPlotData(comparison_table, NULL, FALSE, FALSE)
  df_Main <- display_source$Results
  pvals <- df_Main[[PVar]][match(vars_Statistics[index], df_Main$Outcome)]
  formatted <- rep("", length(pvals))
  valid <- is.finite(pvals)
  formatted[valid] <- format.pval(pvals[valid], digits = 3, eps = 0.001)
  formatted[main & !valid] <- "NA"
  df_Summary[] <- lapply(df_Summary, function(x) htmltools::htmlEscape(as.character(x)))
  df_Summary$Variable[main] <- paste0("<strong>", df_Summary$Variable[main], "</strong>")
  title <- if (PVar == "PValue") "p-value" else "BH-adjusted p-value"
  df_Summary[[title]] <- kableExtra::cell_spec(formatted, "html",
    background = ifelse(valid & pvals < Pthresh, "yellow", ""))
  StatTable <- df_Summary %>%
    kableExtra::kable(format = "html", escape = FALSE) %>%
    kableExtra::kable_styling(bootstrap_options = c("striped", "hover", "condensed", "responsive")) %>%
    kableExtra::scroll_box(width = "100%", height = "500px")
  return(StatTable)
}
