#' Make comparison table with covariate adjustment, effect sizes, and pairwise contrasts
#'
#' This wrapper around Daniel Sjoberg and colleagues' `gtsummary` package
#' summarizes a cohort or compares independent groups. With `group_var`,
#' the function selects a test for each row based on the outcome type,
#' number of groups, covariates and requested method. Use
#' `covariates = c("age", "sex")` to adjust the comparisons and
#' `AddEffectSize = TRUE` to display effect sizes. Group summaries
#' describe the observed data. Each adjusted model uses its own complete cases.
#'
#' @details
#' Continuous variables are numeric variables with more than two unique
#' non-missing values. Numeric variables with exactly two unique values are
#' treated as dichotomous categorical variables unless listed in `continuous_vars`.
#' Comparisons assume independent participants. For repeated measures use a
#' paired or longitudinal analysis. Summaries use available observations while
#' each adjusted model uses its own complete cases. Failed adjusted tests return
#' missing p-values and are excluded from BH correction. Binary logistic models
#' fitted by maximum likelihood are checked for complete and quasi-complete
#' separation by linear programming.
#'
#' For three or more independent groups, parametric comparisons use Welch
#' ANOVA by default. With covariates the default is an HC3 Wald test of the
#' group effect. Single contrasts use approximate Satterthwaite degrees of
#' freedom obtained by matching the first two moments of the HC3 variance
#' under a homoskedastic normal working model. Joint tests use an approximate Hotelling F
#' with a scaled Wishart approximation matching the total variance of the
#' standardized HC3 covariance under the same working model. These are approximate tests for independent rows.
#' Effect sizes retain their usual pooled or model-based definitions.
#'
#' Diagnostics do not choose a test or remove observations. Review the
#' outcome scale and group distributions before interpreting means. Consider
#' a prespecified log scale for positive multiplicative outcomes, or rank
#' tests for distributional questions. Different spreads can affect ranks
#' even with equal medians. Investigate exclusions and perform sensitivity
#' analyses when missingness may depend on the outcome. Small samples and
#' limited overlap can leave a study underpowered.
#'
#' For parametric continuous outcomes, effect sizes are reported as absolute
#' Cohen's d for two-group comparisons and Cohen's f for omnibus comparisons
#' involving more than two groups. With covariates, two-group Cohen's d uses
#' the estimated marginal mean difference divided by the model residual
#' standard deviation, and multi-group Cohen's f is calculated from the Type II
#' ANCOVA group effect. These effect-size scales are not numerically equivalent.
#'
#' For unadjusted nonparametric continuous outcomes, two-group Wilcoxon
#' rank-sum comparisons report absolute rank-biserial correlation, while
#' Kruskal-Wallis comparisons with more than two groups report Cohen's f on
#' pooled average ranks: sqrt(epsilon_R^2 / (1 - epsilon_R^2)), where
#' epsilon_R^2 = H / (n - 1).
#' It describes separation on ranks, whereas ordinary Cohen's f describes
#' separation on the analyzed measurement scale. Perfect rank separation
#' returns Inf; undefined estimates return NA.
#'
#' Rank-biserial correlation and Cramer's V retain their own scales; neither
#' should be interpreted using Cohen's d magnitude thresholds. Effect sizes
#' reported using different methods are not directly comparable numerically.
#'
#' Binary categorical outcomes with covariates are tested using logistic
#' regression likelihood-ratio tests. Multicategory categorical outcomes with
#' covariates are tested using multinomial likelihood-ratio tests.
#'
#' Pairwise comparisons preserve non-standard group labels and variable names.
#'
#' @section Reading the results:
#' `Estimate`, `ConfLow` and `ConfHigh` describe the original test where
#' available. For example, the two-sided Welch test reports the first group
#' mean minus the second. The separate `effect_size` column gives the absolute
#' effect. `signed_effect_size` uses the second group minus the first, regardless
#' of `Referent`. See `Group1`, `Group2` and `ES_Method` for the order and method.
#' If the levels are Control and Treatment, a signed d of -0.5 means the
#' treatment mean is half a standard deviation lower. With covariates, the
#' difference is adjusted and the standard deviation comes from the model.
#' Cramer's V describes the observed counts in the analysis sample, even
#' when the p-value comes from a regression model. It uses Pearson's
#' chi-squared statistic without a continuity or small-sample bias correction.
#'
#' @section Group comparisons:
#' Use `AddEffectSize` to include effect sizes and `AddPairwise` to compare
#' individual groups. Set `Referent` to limit comparisons to one reference
#' group. `PairwiseMethod` controls adjustment within each outcome.
#'
#' @param continuity_correction Apply Yates' correction to two-by-two
#'   chi-squared p-values (default `FALSE`). This does not affect Cramer's V
#'   or Fisher's exact test. Use the same setting when comparing functions.
#' @param data A data frame.
#' @param group_var Character scalar naming the grouping variable.
#' @param variables Character vector of variables to summarize.
#' @param ... Optional additional variable names supplied individually.
#' @param covariates Optional character vector of covariates for adjusted models.
#' @param value_digits Number of digits for descriptive statistics.
#' @param p_digits Number of digits for p-values.
#' @param AddEffectSize Show effect sizes in the table. Changing this option
#'   leaves the statistics in `$Results` unchanged.
#' @param SignedEffectSize If `TRUE`, show signed two-group effects where
#'   available. Positive values indicate higher values or ranks in the second
#'   factor level. Cramer's V and Cohen's f are always unsigned.
#' @param effect_size_digits Number of digits for effect sizes.
#' @param AddPairwise Logical; add pairwise comparison columns.
#' @param PairwiseMethod Within-outcome adjustment for valid pairwise tests.
#' Pairwise columns, bolding and pairwise `Significant` flags use this method
#' and `Pthresh`. `PVar` controls the main tests. `PValue` retains the original
#' test, `AdjustedPValue` the displayed correction and `PValueFDR` separate BH
#' values. Use `"none"` to show uncorrected pairwise p-values.
#' @param Parametric Logical. Choose mean or rank tests without covariates.
#' With covariates this sets the default display only.
#' @param anova_method Unadjusted parametric comparisons with three or more
#' groups use `"welch"` by default. Use `"classical"` for pooled ANOVA.
#' @param ancova_method Adjusted continuous inference. Use `"HC3"` for robust
#' inference with small-sample contrast degrees of freedom, `"classical"` for
#' ordinary Type II ANCOVA, or `"HC3_residual"` for the previous HC3 tests
#' (residual degrees of freedom for two-sided tests and normal one-sided tests).
#' @param binary_method Adjusted binary models use `"standard"` maximum
#' likelihood or `"firth"` penalized likelihood via the optional logistf
#' package. Firth tests use penalized likelihood ratios and signed roots for
#' directional tests. Select the method in advance. No automatic fallback.
#' @param log_vars Optional names of strictly positive continuous outcomes.
#' Use their natural logs throughout summaries, diagnostics, tests and effect
#' sizes. This changes the estimand. Choose the scale before looking at results.
#' Nonpositive or infinite values cause an error. Missing values stay missing.
#' @param diagnostics Include group-level `Diagnostics` and flag concerns in
#' analysis notes. Flags include fewer than 10 complete observations, 20%
#' exclusions or a 10 percentage point gap, a twofold SD ratio, absolute
#' standardized third moment of at least 1.5, observations beyond three IQRs
#' from either quartile, observed or expected cells below five, and group
#' indicator R-squared of at least 0.9 on the covariates. These are screening
#' heuristics. SD and skew describe observed outcomes among complete cases.
#' @param alternative Hypothesis alternative. Defaults to `"two.sided"`.
#' For a two-level group factor, `"greater"` tests whether the second factor
#' level is greater than the first; `"less"` tests the reverse. Directional
#' hypotheses should be chosen before inspecting the data.
#' @param ParametricDisplay Logical; display continuous summaries as mean (SD).
#' If `FALSE`, display the median and interquartile range (IQR). Defaults to `Parametric`.
#' @param IncludeOverallN Logical; add N column.
#' @param IncludeMissing Logical; include missing rows in summaries.
#' @param suppress_warnings Logical; suppress selected gtsummary warnings.
#' @param Referent Optional reference group. When specified, contrasts use
#' comparison minus referent, as in [MakePairwiseHeatmap()]. One-sided
#' hypotheses still follow factor order. With no referent, two-sided pairs
#' retain the order of the factor levels.
#' @param IncludeOverallStats Logical; add overall summary column.
#' @param ShowPositiveBinaryOnLabel Logical; for binary variables, show only the
#' second factor level (larger numeric value or TRUE), the event used for
#' directional tests. Set to FALSE to display both levels.
#' @param continuous_vars Optional names of numeric outcomes to treat as
#' continuous even when only two distinct values are observed.
#' @param id_var Optional participant ID column name. Rejects missing or
#' repeated IDs when supplied.
#' @param fisher_seed Local random seed for simulated Fisher tests on larger
#' tables (10,000 replicates). Use NULL to follow the caller's random stream.
#' @param CatMethod For two-sided unadjusted categorical comparisons, `"auto"`
#'   selects Fisher's test when any expected count is below five. Otherwise it
#'   uses Pearson's chi-squared test. Choose `"chisq"` or `"fisher"` to override
#'   this rule. Fisher's test is exact for two-by-two tables and simulated for
#'   larger tables. Check `Test` and `MinExpected` in `Results`.
#' @param MultiCatAdjusted Adjusted multicategory method. Currently
#' `"multinomial_LR"` or `"none"`.
#' @param ShowNotes Whether to show the Analysis notes column. One of `"auto"`,
#' `"always"`, or `"never"`.
#' @param NotesPosition Analysis notes column position. One of `"last"`, `"after_test"`,
#' or `"before_pairwise"`.
#' @param Relabel Logical; if TRUE (default), use attached variable labels.
#' @param TreatOrdinalAs How ordinal variables are treated: `"Categorical"`,
#' `"Continuous"`, `"Both"`, or `"Exclude"`.
#' @param addQ Logical; add Benjamini-Hochberg FDR q-values across valid main
#' outcome tests. Defaults to `FALSE`. Uses the reported main p-values, including
#' covariate adjustment when applicable. Missing tests are excluded. Q-values
#' appear only on main outcome rows, with values below `Pthresh` bolded independently
#' of p-values. Pairwise columns are unchanged. Summary-only tables omit q-values.
#' @param PVar Choose `"PValue"` for raw main tests or `"PValueFDR"` for
#'   Benjamini–Hochberg (BH) adjustment across testable outcomes. `addQ = TRUE`
#'   displays the q-value column. `PairwiseMethod` controls comparisons within each
#'   outcome separately.
#'
#' @return Print `comparison` to see the table. Use `comparison$Results` for
#' estimates, p-values and test status. Check `comparison$Diagnostics` for counts,
#' exclusions and flags by outcome and group. `comparison$Metadata$Failed` records
#' unavailable tests.
#'
#' Diagnostics are on by default for group comparisons. Summary-only calls,
#' including a grouping variable with just one retained level, return before this
#' component is added.
#'
#' @references
#' `gtsummary::tbl_summary()` creates the descriptive table. Depending on
#' the analysis, adjusted tests use `car`, `sandwich`, `nnet` or `logistf`.
#' Pairwise contrasts use `emmeans`.
#'
#' Sjoberg D, Whiting K, Curry M, Lavery J, Larmarange J (2021).
#' Reproducible Summary Tables with the gtsummary Package. The R Journal,
#' 13(1), 570-580. \doi{10.32614/RJ-2021-053}
#'
#' Fox J, Weisberg S (2019). An R Companion to Applied Regression, Third
#' edition. Sage, Thousand Oaks CA.
#'
#' Zeileis A (2004). Econometric Computing with HC and HAC Covariance Matrix
#' Estimators. Journal of Statistical Software, 11(10), 1-17.
#' \doi{10.18637/jss.v011.i10}
#'
#' Lenth R, Piaskowski J (2026). emmeans: Estimated Marginal Means, aka
#' Least-Squares Means. R package version 2.0.3.
#' \doi{10.32614/CRAN.package.emmeans}
#'
#' Venables WN, Ripley BD (2002). Modern Applied Statistics with S, Fourth
#' edition. Springer, New York. ISBN 0-387-95457-0.
#' \doi{10.1007/978-0-387-21706-2}
#'
#' Heinze G, Ploner M, Jiricka L, Steiner G (2025). logistf: Firth's
#' Bias-Reduced Logistic Regression. R package version 1.26.1.
#' \doi{10.32614/CRAN.package.logistf}
#'
#' @examples
#' library(dplyr)
#'
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' vars_Biomarkers <- c("AXL", "Adiponectin")
#' comparison <- MakeComparisonTable(
#'   data = df_All, group_var = "Diagnosis",
#'   variables = vars_Biomarkers, addQ = TRUE
#' )
#' comparison
#' comparison$Diagnostics
#' comparison$Results %>%
#'   dplyr::select(Outcome, N, Estimate, effect_size, signed_effect_size, PValueFDR)
#' Plot2GroupStats(comparison, x_axis = "signed_effect")$plot
#'
#' \donttest{
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' vars_Compare <- c("age", "sex", "AXL", "Adiponectin", "tau", "p_tau")
#'
#' # Two groups, default tests
#' MakeComparisonTable(
#'   data = df_All,
#'   group_var = "Diagnosis",
#'   variables = vars_Compare
#' )
#'
#' # Pre-specified directional hypothesis: the second Diagnosis factor level
#' # is greater than the first. Set the factor order deliberately before testing.
#' df_All$Diagnosis <- factor(df_All$Diagnosis, levels = c("Control", "Impaired"))
#' MakeComparisonTable(
#'   data = df_All,
#'   group_var = "Diagnosis",
#'   variables = c("AXL", "Adiponectin"),
#'   alternative = "greater"
#' )
#'
#' # With effect sizes
#' MakeComparisonTable(
#'   data = df_All,
#'   group_var = "Diagnosis",
#'   variables = vars_Compare,
#'   AddEffectSize = TRUE, SignedEffectSize = TRUE
#' )
#'
#' # Collapse the six APOE genotypes into three risk groups
#' df_All$ApoeGroup <- factor(
#'   dplyr::case_when(
#'     df_All$Genotype %in% c("E2E2", "E2E3") ~ "E2 carrier",
#'     df_All$Genotype == "E3E3" ~ "E3/E3",
#'     TRUE ~ "E4 carrier"
#'   ),
#'   levels = c("E2 carrier", "E3/E3", "E4 carrier")
#' )
#'
#' # Three groups, with pairwise contrasts
#' MakeComparisonTable(
#'   data = df_All,
#'   group_var = "ApoeGroup",
#'   variables = vars_Compare,
#'   AddEffectSize = TRUE,
#'   AddPairwise = TRUE
#' )
#'
#' # FDR instead of Bonferroni across the contrasts
#' MakeComparisonTable(
#'   data = df_All,
#'   group_var = "ApoeGroup",
#'   variables = c("age", "tau", "p_tau"),
#'   AddPairwise = TRUE,
#'   PairwiseMethod = "fdr"
#' )
#'
#' # FDR across main outcomes, alongside within-outcome pairwise correction
#' MakeComparisonTable(
#'   data = df_All,
#'   group_var = "ApoeGroup",
#'   variables = vars_Compare,
#'   AddPairwise = TRUE,
#'   addQ = TRUE
#' )
#'
#' # Every group against one reference level
#' MakeComparisonTable(
#'   data = df_All,
#'   group_var = "ApoeGroup",
#'   variables = c("age", "tau", "p_tau"),
#'   AddPairwise = TRUE,
#'   Referent = "E3/E3"
#' )
#'
#' # Adjusted for age and sex
#' MakeComparisonTable(
#'   data = df_All,
#'   group_var = "Diagnosis",
#'   variables = c("AXL", "Adiponectin", "tau", "p_tau"),
#'   covariates = c("age", "sex")
#' )
#'
#' # Rank-based tests for the continuous variables
#' MakeComparisonTable(
#'   data = df_All,
#'   group_var = "Diagnosis",
#'   variables = vars_Compare,
#'   Parametric = FALSE
#' )
#'
#' # Overall column and explicit missing counts
#' MakeComparisonTable(
#'   data = df_All,
#'   group_var = "Diagnosis",
#'   variables = vars_Compare,
#'   IncludeOverallN = TRUE,
#'   IncludeMissing = TRUE
#' )
#' }
#' @param DataFrame \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param CompVariable \strong{Deprecated} (since 19.15.0). Use \code{group_var} instead.
#' @param Variables \strong{Deprecated} (since 19.15.0). Use \code{variables} instead.
#' @param Covariates \strong{Deprecated} (since 19.15.0). Use \code{covariates} instead.
#' @param ValueDigits \strong{Deprecated} (since 19.15.0). Use \code{value_digits} instead.
#' @param pDigits \strong{Deprecated} (since 19.15.0). Use \code{p_digits} instead.
#' @param EffectSizeDigits \strong{Deprecated} (since 19.15.0). Use \code{effect_size_digits} instead.
#' @details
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
#' @seealso [See full example](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html)
#' @seealso [ApplyFDRCorrection()],
#'   [MakePairwiseHeatmap()],
#'   [CreateStatisticsTable()],
#'   [CreateSummaryTable()]
MakeComparisonTable <- function(data,
    group_var = NULL,
    variables,
    ...,
    covariates = NULL,
    value_digits = 2,
    p_digits = 3,
    AddEffectSize = FALSE,
    effect_size_digits = 2,
    AddPairwise = FALSE,
    PairwiseMethod = "bonferroni",
    Parametric = TRUE,
    alternative = c("two.sided", "greater", "less"),
    ParametricDisplay = NULL,
    IncludeOverallN = FALSE,
    IncludeMissing = FALSE,
    suppress_warnings = FALSE,
    Referent = NULL,
    IncludeOverallStats = FALSE,
    ShowPositiveBinaryOnLabel = TRUE,
    CatMethod = c("auto", "chisq", "fisher"),
    MultiCatAdjusted = c("multinomial_LR", "none"),
    ShowNotes = c("auto", "always", "never"),
    NotesPosition = c("last", "after_test", "before_pairwise"),
    Relabel = TRUE,
    TreatOrdinalAs = "Categorical",
    DataFrame = lifecycle::deprecated(),
    CompVariable = lifecycle::deprecated(),
    Variables = lifecycle::deprecated(),
    Covariates = lifecycle::deprecated(),
    ValueDigits = lifecycle::deprecated(),
    pDigits = lifecycle::deprecated(),
    EffectSizeDigits = lifecycle::deprecated(),
    addQ = FALSE,
    Pthresh = 0.05,
    PVar = "PValue",
    continuous_vars = NULL,
    id_var = NULL,
    fisher_seed = 1L,
    anova_method = c("welch", "classical"),
    ancova_method = c("HC3", "classical", "HC3_residual"),
    binary_method = c("standard", "firth"),
    diagnostics = TRUE,
    log_vars = NULL,
    SignedEffectSize = FALSE,
    continuity_correction = FALSE) {
  if (!is.logical(continuity_correction) || length(continuity_correction) != 1L || is.na(continuity_correction)) {
    stop("continuity_correction must be TRUE or FALSE.")
  }
  for (flag in list(AddEffectSize, SignedEffectSize)) {
    if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) {
      stop("AddEffectSize and SignedEffectSize must each be TRUE or FALSE.")
    }
  }
  anova_method <- match.arg(anova_method)
  ancova_method <- match.arg(ancova_method)
  binary_method <- match.arg(binary_method)
  if (!is.logical(diagnostics) || length(diagnostics) != 1L || is.na(diagnostics)) {
    stop("diagnostics must be TRUE or FALSE.")
  }
  if (binary_method == "firth" && !requireNamespace("logistf", quietly = TRUE)) {
    stop("Install the logistf package to use binary_method = 'firth'.")
  }
  .scidr_inference <- ScidrStartInference("MakeComparisonTable", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  if (!is.logical(addQ) || length(addQ) != 1L || is.na(addQ)) {
    stop("addQ must be a single nonmissing logical value.")
  }

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "MakeComparisonTable(DataFrame)", "MakeComparisonTable(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data
  if (lifecycle::is_present(CompVariable)) {
    lifecycle::deprecate_warn("19.15.0", "MakeComparisonTable(CompVariable)", "MakeComparisonTable(group_var)")
    group_var <- CompVariable
  }
  CompVariable <- group_var
  if (lifecycle::is_present(Variables)) {
    lifecycle::deprecate_warn("19.15.0", "MakeComparisonTable(Variables)", "MakeComparisonTable(variables)")
    variables <- Variables
  }
  if (!missing(variables)) Variables <- variables
  if (lifecycle::is_present(Covariates)) {
    lifecycle::deprecate_warn("19.15.0", "MakeComparisonTable(Covariates)", "MakeComparisonTable(covariates)")
    covariates <- Covariates
  }
  Covariates <- if (length(covariates)) unique(covariates) else NULL
  if (!is.null(fisher_seed)) withr::local_seed(fisher_seed)
  ComparisonCheckIDs(DataFrame, id_var)
  .scidr_inference$InputRows <- nrow(DataFrame)
  if (!is.null(id_var)) .scidr_inference$Participants <- length(unique(DataFrame[[id_var]]))
  if (any(CompVariable %in% Covariates)) stop("group_var cannot also be a covariate.")
  if (lifecycle::is_present(ValueDigits)) {
    lifecycle::deprecate_warn("19.15.0", "MakeComparisonTable(ValueDigits)", "MakeComparisonTable(value_digits)")
    value_digits <- ValueDigits
  }
  ValueDigits <- value_digits
  if (lifecycle::is_present(pDigits)) {
    lifecycle::deprecate_warn("19.15.0", "MakeComparisonTable(pDigits)", "MakeComparisonTable(p_digits)")
    p_digits <- pDigits
  }
  pDigits <- p_digits
  if (lifecycle::is_present(EffectSizeDigits)) {
    lifecycle::deprecate_warn("19.15.0", "MakeComparisonTable(EffectSizeDigits)", "MakeComparisonTable(effect_size_digits)")
    effect_size_digits <- EffectSizeDigits
  }
  EffectSizeDigits <- effect_size_digits


  if (is.null(ParametricDisplay)) {
    ParametricDisplay <- Parametric
  }

  CatMethod <- match.arg(CatMethod)
  alternative <- match.arg(alternative)
  MultiCatAdjusted <- match.arg(MultiCatAdjusted)
  ShowNotes <- match.arg(ShowNotes)
  NotesPosition <- match.arg(NotesPosition)

  extra_vars <- list(...)
  if (length(extra_vars) > 0) {
    extra_vars <- unlist(extra_vars, use.names = FALSE)
    if (!is.character(extra_vars)) {
      stop("Unnamed arguments in ... must be character variable names.")
    }
    Variables <- c(Variables, extra_vars)
  }

  if (!is.character(Variables)) {
    stop("Variables must be a character vector.")
  }

  Variables <- unique(Variables)

  req_pkgs <- c(
    "gtsummary", "dplyr", "tidyr", "purrr", "tibble", "rlang",
    "tidyselect", "car", "emmeans", "sandwich"
  )

  ok <- vapply(req_pkgs, requireNamespace, logical(1), quietly = TRUE)
  if (any(!ok)) {
    stop("Please install: ", paste(req_pkgs[!ok], collapse = ", "))
  }

  if (is.null(PairwiseMethod)) {
    PairwiseMethod <- "none"
  }

  valid_methods <- c("none", stats::p.adjust.methods)
  if (!is.character(PairwiseMethod) ||
      length(PairwiseMethod) != 1 ||
      !(PairwiseMethod %in% valid_methods)) {
    stop(
      "PairwiseMethod must be one of: ",
      paste(valid_methods, collapse = ", "),
      ". Got: ",
      paste(PairwiseMethod, collapse = ", ")
    )
  }

  comp_present <- !is.null(CompVariable) &&
    is.character(CompVariable) &&
    length(CompVariable) == 1 &&
    CompVariable %in% names(DataFrame)

  if (!is.null(CompVariable)) {
    ScidrValidateVariable(DataFrame, CompVariable, "group_var")
    DataFrame <- ScidrPrepareCategorical(DataFrame, CompVariable, "group_var")
  }
  overall_mode <- !comp_present

  if (!all(Variables %in% names(DataFrame))) {
    stop(
      "Variable(s) not found: ",
      paste(setdiff(Variables, names(DataFrame)), collapse = ", ")
    )
  }

  if (!is.null(Covariates) && !all(Covariates %in% names(DataFrame))) {
    stop(
      "Covariate(s) not found: ",
      paste(setdiff(Covariates, names(DataFrame)), collapse = ", ")
    )
  }

  if (!is.null(Referent) && (!is.character(Referent) || length(Referent) != 1)) {
    stop("Referent must be a single character level name or NULL.")
  }

  if (!is.null(Covariates)) {
    drop_cov_from_vars <- intersect(Variables, Covariates)
    if (length(drop_cov_from_vars)) {
      warning("Dropping covariate(s) from Variables: ", paste(drop_cov_from_vars, collapse = ", "))
      Variables <- setdiff(Variables, Covariates)
    }
  }

  if (!length(Variables)) {
    stop("No variables left to summarise after removing covariates from Variables.")
  }

  group_label <- if (overall_mode) {
    NULL
  } else {
    ScidrDisplayLabels(DataFrame, CompVariable, Relabel)[[CompVariable]]
  }
  covariate_labels <- if (is.null(Covariates)) {
    character(0)
  } else {
    unname(ScidrDisplayLabels(DataFrame, Covariates, Relabel))
  }

  ordinal <- ConvertOrdinalToNumeric(
    DataFrame, Variables, TreatOrdinalAs = TreatOrdinalAs,
    Relabel = Relabel, ReturnMetadata = TRUE
  )
  DataFrame <- ordinal$data
  Variables <- ordinal$variables
  DataFrame <- ScidrApplyDisplayLabels(DataFrame, Variables, Relabel)
  # Results must use the columns requested after ordinal expansion or exclusion.
  data <- DataFrame
  .scidr_inference$InputAxes$Outcome <- Variables

  as_factor_drop <- function(x) {
    if (is.factor(x)) return(droplevels(x))
    if (is.logical(x)) return(factor(x, levels = c(FALSE, TRUE)))
    factor(x)
  }

  btick <- function(x) {
    ScidrQuoteFormulaNames(as.character(x))
  }

  fmla <- function(lhs, rhs_terms) {
    ScidrRegressionFormula(as.character(rhs_terms), outcome = lhs)
  }

  pair_label <- function(a, b) {
    paste(a, b, sep = " - ")
  }

  pair_key <- pair_label

  RecordPairwiseP <- function(df_Pairs, variable) {
    if (!nrow(df_Pairs)) return(invisible(NULL))
    pairs <- lapply(df_Pairs$contrast_label, function(label) {
      index <- which(vapply(combos_all, function(cp) identical(pair_label(cp[1], cp[2]), label), logical(1)))
      if (length(index)) combos_all[[index[1]]] else character()
    })
    covs <- if (variable %in% vars_adjusted) Covariates
    complete <- stats::complete.cases(df[, unique(c(variable, CompVariable, covs)), drop = FALSE])
    n <- vapply(pairs, function(cp) sum(complete & df[[CompVariable]] %in% cp), numeric(1))
    if (length(covs) && treat_as_continuous[[variable]]) n[] <- sum(complete)
    .scidr_inference$PairwisePValues[[length(.scidr_inference$PairwisePValues) + 1L]] <- tibble::tibble(
      Outcome = variable, Predictor = CompVariable, Term = df_Pairs$contrast_label,
      ReferenceLevel = vapply(pairs, function(cp) cp[2], character(1)),
      ComparisonLevel = vapply(pairs, function(cp) cp[1], character(1)),
      Test = df_Pairs[["Test"]], MinExpected = df_Pairs[["MinExpected"]],
      PValue = df_Pairs$p_val, N = n, TestRole = "Pairwise")
    invisible(NULL)
  }

  fmt_p <- function(p, digits = 3) {
    if (is.na(p)) return(NA_character_)
    p <- max(p, .Machine$double.xmin)
    format.pval(p, digits = digits, eps = 10^-digits)
  }


  robust_group_p <- function(fit_lm, group_term) {
    V <- tryCatch(sandwich::vcovHC(fit_lm, type = "HC3"), error = function(e) NULL)
    if (is.null(V)) return(NA_real_)

    mm <- tryCatch(stats::model.matrix(fit_lm), error = function(e) NULL)
    if (is.null(mm)) return(NA_real_)

    term_labels <- attr(stats::terms(fit_lm), "term.labels")
    group_pos <- match(ScidrQuoteFormulaNames(group_term), term_labels)

    if (is.na(group_pos)) return(NA_real_)

    assign_vec <- attr(mm, "assign")
    idx <- which(assign_vec == group_pos)
    idx <- idx[idx != 1]

    if (!length(idx)) return(NA_real_)

    cn <- colnames(mm)

    L <- matrix(0, nrow = length(idx), ncol = length(cn))
    L[cbind(seq_along(idx), idx)] <- 1
    colnames(L) <- cn

    lh <- tryCatch(
      car::linearHypothesis(fit_lm, hypothesis.matrix = L, vcov. = V, test = "F"),
      error = function(e) NULL
    )

    if (is.null(lh) || !"Pr(>F)" %in% colnames(lh)) {
      return(NA_real_)
    }

    as.numeric(lh[2, "Pr(>F)"])
  }

  ValidLinearFit <- ComparisonValidFit

  LogisticProblem <- RegressionLogisticProblem

  multinom_lr_p <- function(df_cc, y, group, covs) {
    if (!requireNamespace("nnet", quietly = TRUE)) {
      return(list(p = NA_real_, label = "Multinomial LR (nnet missing)"))
    }

    df_cc[[y]] <- droplevels(as_factor_drop(df_cc[[y]]))

    if (nlevels(df_cc[[y]]) < 3) {
      return(list(p = NA_real_, label = "Multinomial LR (collapsed)"))
    }

    f_full <- fmla(y, c(group, covs))
    f_red <- if (length(covs)) fmla(y, covs) else stats::as.formula(paste(btick(y), "~ 1"))

    m_full <- tryCatch(ScidrObserveInference(nnet::multinom(f_full, data = df_cc, trace = FALSE)), error = function(e) NULL)
    m_red <- tryCatch(ScidrObserveInference(nnet::multinom(f_red, data = df_cc, trace = FALSE)), error = function(e) NULL)

    if (is.null(m_full) || is.null(m_red) || m_full$convergence != 0 ||
        m_red$convergence != 0 || m_full$rank < ncol(stats::coef(m_full)) ||
        m_full$rank >= nrow(df_cc)) {
      return(list(p = NA_real_, label = "Multinomial LR (failed)"))
    }

    lr <- 2 * (as.numeric(stats::logLik(m_full)) - as.numeric(stats::logLik(m_red)))
    df_lr <- attr(stats::logLik(m_full), "df") - attr(stats::logLik(m_red), "df")

    if (!is.finite(lr) || lr < -1e-7 || !is.finite(df_lr) || df_lr <= 0) {
      return(list(p = NA_real_, label = "Multinomial LR (invalid)"))
    }

    list(
      p = stats::pchisq(lr, df = df_lr, lower.tail = FALSE),
      label = "Multinomial LR"
    )
  }

  pairwise_cat_lr <- function(df_cc, y, group, covs, combos, PairwiseMethod) {
    out <- purrr::map_dfr(combos, function(cp) {
      a <- cp[1]
      b <- cp[2]

      sub <- df_cc[df_cc[[group]] %in% c(a, b), , drop = FALSE]
      sub[[group]] <- droplevels(as_factor_drop(sub[[group]]))
      sub[[y]] <- droplevels(as_factor_drop(sub[[y]]))

      if (nlevels(sub[[group]]) < 2 || nrow(sub) < 5) {
        return(tibble::tibble(
          key = pair_key(a, b),
          contrast_label = pair_label(a, b),
          p_val = NA_real_
        ))
      }

      k <- nlevels(sub[[y]])

      if (k < 2) {
        return(tibble::tibble(
          key = pair_key(a, b),
          contrast_label = pair_label(a, b),
          p_val = NA_real_
        ))
      }

      f_full <- fmla(y, c(group, covs))
      f_red <- if (length(covs)) fmla(y, covs) else stats::as.formula(paste(btick(y), "~ 1"))

      if (k == 2 && binary_method == "firth") {
        return(tibble::tibble(
          key = pair_key(a, b), contrast_label = pair_label(a, b),
          p_val = ComparisonFirth(sub, f_full, sub[[group]], "two.sided")
        ))
      }
      if (k == 2) {
        m_full <- tryCatch(ScidrObserveInference(stats::glm(f_full, data = sub, family = stats::binomial())), error = function(e) NULL)
        m_red <- tryCatch(ScidrObserveInference(stats::glm(f_red, data = sub, family = stats::binomial())), error = function(e) NULL)

        if (!is.null(LogisticProblem(m_full)) || !is.null(LogisticProblem(m_red))) {
          return(tibble::tibble(
            key = pair_key(a, b),
            contrast_label = pair_label(a, b),
            p_val = NA_real_
          ))
        }

        an <- tryCatch(stats::anova(m_red, m_full, test = "Chisq"), error = function(e) NULL)
        p <- if (!is.null(an) && "Pr(>Chi)" %in% names(an)) as.numeric(an$`Pr(>Chi)`[2]) else NA_real_

        return(tibble::tibble(
          key = pair_key(a, b),
          contrast_label = pair_label(a, b),
          p_val = p
        ))
      }

      p <- multinom_lr_p(sub, y, group, covs)$p

      tibble::tibble(
        key = pair_key(a, b),
        contrast_label = pair_label(a, b),
        p_val = p
      )
    })

    RecordPairwiseP(out, y)
    if (!identical(PairwiseMethod, "none")) {
      out$p_val <- ComparisonAdjust(out$p_val, PairwiseMethod)
    }

    out
  }

  cols <- c(Variables, Covariates)
  if (!overall_mode) cols <- c(CompVariable, cols)

  if (length(log_vars)) {
    DataFrame <- ComparisonLogData(DataFrame, setdiff(Variables, CompVariable), log_vars, Relabel, continuous_vars)
    data <- DataFrame
  }
  df <- dplyr::select(DataFrame, tidyselect::all_of(cols))

  if (!overall_mode) {
    df[[CompVariable]] <- as_factor_drop(df[[CompVariable]])
  }

  if (!overall_mode && !length(unique(stats::na.omit(df[[CompVariable]])))) {
    return(gtsummary::tbl_summary(df[Variables]))
  }

  keep <- Variables[vapply(Variables, function(v) {
    x <- df[[v]]
    length(unique(x[!is.na(x)])) >= 2
  }, logical(1))]

  drop <- setdiff(Variables, keep)
  if (length(drop)) {
    warning("Dropping constant variable(s): ", paste(drop, collapse = ", "))
  }

  Variables <- keep

  if (!length(Variables)) {
    return(gtsummary::tbl_summary(data.frame(Unavailable = NA_real_)))
  }

  n_unique <- vapply(Variables, function(v) length(unique(df[[v]][!is.na(df[[v]])])), integer(1))
  is_num <- vapply(Variables, function(v) is.numeric(df[[v]]), logical(1))
  is_dich <- n_unique == 2
  if (length(continuous_vars) && !all(continuous_vars %in% Variables[is_num])) {
    stop("continuous_vars must name nonconstant numeric outcomes.")
  }
  treat_as_continuous <- is_num & (!is_dich | Variables %in% continuous_vars)
  vars_binary <- Variables[is_dich & !treat_as_continuous]
  vars_adjusted <- if (is.null(Covariates)) character() else if (MultiCatAdjusted == "none") {
    union(Variables[treat_as_continuous], vars_binary)
  } else Variables

  numeric_cont <- Variables[treat_as_continuous]
  binary_type <- if (ShowPositiveBinaryOnLabel) "dichotomous" else "categorical"
  type_list <- c(
    rlang::set_names(as.list(rep("continuous", length(numeric_cont))), numeric_cont),
    rlang::set_names(as.list(rep(binary_type, length(vars_binary))), vars_binary)
  )
  if (!length(type_list)) type_list <- NULL

  value_list <- NULL
  if (ShowPositiveBinaryOnLabel && length(vars_binary)) {
    value_list <- lapply(df[vars_binary], function(x) {
      if (is.logical(x)) return(TRUE)
      if (is.numeric(x)) return(max(x, na.rm = TRUE))
      levels(as_factor_drop(x))[2]
    })
  }

  stat_cont <- if (ParametricDisplay) "{mean} ({sd})" else "{median} [{p25}, {p75}]"
  stat_cat <- "{n} ({p}%)"

  build_tbl_summary <- function(by_var = NULL) {
    if (is.null(by_var)) {
      return(gtsummary::tbl_summary(
        df,
        include = tidyselect::all_of(Variables),
        missing = if (IncludeMissing) "ifany" else "no",
        statistic = list(
          gtsummary::all_continuous() ~ stat_cont,
          gtsummary::all_categorical() ~ stat_cat
        ),
        digits = list(gtsummary::all_continuous() ~ ValueDigits),
        type = type_list,
        value = value_list
      ))
    }

    gtsummary::tbl_summary(
      df,
      by = tidyselect::all_of(by_var),
      include = tidyselect::all_of(Variables),
      missing = if (IncludeMissing) "ifany" else "no",
      statistic = list(
        gtsummary::all_continuous() ~ stat_cont,
        gtsummary::all_categorical() ~ stat_cat
      ),
      digits = list(gtsummary::all_continuous() ~ ValueDigits),
      type = type_list,
      value = value_list
    )
  }

  if (overall_mode) {
    tbl <- if (suppress_warnings) suppressWarnings(build_tbl_summary()) else build_tbl_summary()

    if (IncludeOverallN) tbl <- tbl %>% gtsummary::add_n()

    cap <- sprintf(
      "Overall summary (display: %s; categorical global test: %s).",
      if (ParametricDisplay) "mean (SD)" else "median [IQR]",
      CatMethod
    )

    return(tbl %>% gtsummary::modify_caption(cap))
  }

  tbl <- if (suppress_warnings) {
    suppressWarnings(build_tbl_summary(CompVariable))
  } else {
    build_tbl_summary(CompVariable)
  }

  if (isTRUE(IncludeOverallStats)) {
    tbl <- tbl %>% gtsummary::add_overall(last = FALSE)
  }

  if (IncludeOverallN) tbl <- tbl %>% gtsummary::add_n()

  if (nlevels(df[[CompVariable]]) < 2) {
    cap <- sprintf("Overall summary (only one level present in '%s').", CompVariable)
    return(tbl %>% gtsummary::modify_caption(cap))
  }

  lvls_all <- levels(droplevels(as_factor_drop(df[[CompVariable]])))

  if (!identical(alternative, "two.sided") && length(lvls_all) != 2) {
    alternative <- "two.sided"
    warning(
      "`alternative` is only available for two-group comparisons; retaining existing two-sided/global tests.",
      call. = FALSE
    )
  }
  if (!identical(alternative, "two.sided") && length(lvls_all) == 2 &&
      any(!treat_as_continuous & n_unique > 2)) {
    warning(
      "`alternative` is not defined for multicategory outcomes; retaining existing two-sided/global tests for those rows.",
      call. = FALSE
    )
  }

  combos_all <- if (!is.null(Referent)) {
    if (!Referent %in% lvls_all) stop("Referent level not found: ", Referent)
    lapply(setdiff(lvls_all, Referent), function(x) c(x, Referent))
  } else {
    if (alternative != "two.sided") list(rev(lvls_all)) else utils::combn(lvls_all, 2, simplify = FALSE)
  }

  if (AddPairwise && anyDuplicated(vapply(combos_all, function(cp) pair_label(cp[1], cp[2]), character(1)))) {
    stop("Group names produce ambiguous pairwise labels. Rename the affected groups.")
  }

  # Reuse the fitted model for the standardized contrast.
  adjusted_effects <- new.env(parent = emptyenv())
  pdat <- purrr::map_dfr(Variables, function(var) {
    is_cont <- isTRUE(treat_as_continuous[var])
    notes <- NA_character_

    df_vg <- df[stats::complete.cases(df[, c(var, CompVariable), drop = FALSE]), , drop = FALSE]
    df_vg[[CompVariable]] <- droplevels(as_factor_drop(df_vg[[CompVariable]]))

    if (nlevels(df_vg[[CompVariable]]) < 2) {
      return(tibble::tibble(
        variable = var,
        p_unadj = NA_real_,
        p_adj = NA_real_,
        test_label = "Insufficient groups",
        Notes = "Insufficient group levels after filtering"
      ))
    }

    if (is_cont) {
      k <- nlevels(df_vg[[CompVariable]])
      directional <- !identical(alternative, "two.sided") && k == 2

      if (!is.null(Covariates)) {
        cols_cc <- c(var, CompVariable, Covariates)
        df_cc <- df[stats::complete.cases(df[, cols_cc, drop = FALSE]), , drop = FALSE]
        df_cc[[CompVariable]] <- droplevels(as_factor_drop(df_cc[[CompVariable]]))

        dropped_levels <- setdiff(lvls_all, levels(df_cc[[CompVariable]]))

        if (length(dropped_levels)) {
          notes <- paste0(
            "Adjusted analyses dropped group level(s): ",
            paste(dropped_levels, collapse = ", "),
            " (complete-case filtering on outcome + covariates)."
          )
        }

        if (nlevels(df_cc[[CompVariable]]) < 2 || nrow(df_cc) < 3) {
          return(tibble::tibble(
            variable = var,
            p_unadj = NA_real_,
            p_adj = NA_real_,
            test_label = "Insufficient data (adjusted)",
            Notes = notes
          ))
        }

        fit <- tryCatch(ScidrObserveInference(stats::lm(fmla(var, c(CompVariable, Covariates)), data = df_cc)), error = function(e) NULL)

        if (!ValidLinearFit(fit)) {
          return(tibble::tibble(
            variable = var,
            p_unadj = NA_real_,
            p_adj = NA_real_,
            test_label = "Model failed (adjusted)",
            Notes = notes
          ))
        }

        adjusted_effects[[var]] <- tryCatch(
          .ComparisonAdjustedEffect(fit, df_cc[[CompVariable]]),
          error = function(e) NA_real_
        )
        p_un <- if (directional && nlevels(df_cc[[CompVariable]]) == 2) {
          .ScidrDirectedContinuousP(df_cc[[var]], df_cc[[CompVariable]], Parametric, alternative)
        } else {
          tryCatch(
            summary(stats::aov(fmla(var, CompVariable), data = df_cc))[[1]][1, "Pr(>F)"],
            error = function(e) NA_real_
          )
        }

        if (ancova_method == "classical") {
          a2 <- tryCatch(car::Anova(fit, type = 2), error = function(e) NULL)
          group_row <- if (is.null(a2)) {
            NA_integer_
          } else {
            group_rows <- match(c(CompVariable, btick(CompVariable)), rownames(a2), nomatch = 0L)
            group_rows <- group_rows[group_rows > 0L]
            if (length(group_rows)) group_rows[1] else NA_integer_
          }

          p_adj <- if (directional && nlevels(df_cc[[CompVariable]]) == 2) {
            .ScidrDirectedCoefficientP(fit, CompVariable, alternative)
          } else if (!is.na(group_row)) {
            as.numeric(a2[group_row, "Pr(>F)"])
          } else {
            NA_real_
          }

          return(tibble::tibble(
            variable = var,
            p_unadj = p_un,
            p_adj = p_adj,
            test_label = if (directional) "ANCOVA directional contrast" else "ANCOVA (Type II)",
            Notes = if (directional) paste(na.omit(c(notes, paste0("One-sided: ", .ScidrDirectionLabel(df_cc[[CompVariable]], alternative)))), collapse = " ") else notes
          ))
        }

        small_df <- ancova_method == "HC3"
        p_rb <- if (!ComparisonStableHC3(fit)) {
          notes <- paste(na.omit(c(notes, "HC3 unavailable at unit leverage.")), collapse = " ")
          NA_real_
        } else if (small_df) {
          tryCatch(ComparisonHC3(fit, df_cc[[CompVariable]], if (directional) alternative else "two.sided"),
                   error = function(e) NA_real_)
        } else if (directional && nlevels(df_cc[[CompVariable]]) == 2) {
          .ScidrDirectedCoefficientP(fit, CompVariable, alternative, robust = TRUE)
        } else {
          robust_group_p(fit, CompVariable)
        }

        return(tibble::tibble(
          variable = var,
          p_unadj = p_un,
          p_adj = p_rb,
          test_label = if (small_df) {
            if (nlevels(df_cc[[CompVariable]]) == 2) "HC3 ANCOVA (Satterthwaite)" else "HC3 ANCOVA (approximate Hotelling F)"
          } else if (directional) "Robust ANCOVA directional contrast (HC3)" else "Robust ANCOVA (HC3 Wald)",
          Notes = if (directional) paste(na.omit(c(notes, paste0("One-sided: ", .ScidrDirectionLabel(df_cc[[CompVariable]], alternative)))), collapse = " ") else notes
        ))
      }

      if (Parametric) {
        if (k == 2) {
          p_un <- if (directional) {
            .ScidrDirectedContinuousP(df_vg[[var]], df_vg[[CompVariable]], TRUE, alternative)
          } else {
            tryCatch(
              ScidrObserveInference(stats::t.test(fmla(var, CompVariable), data = df_vg, var.equal = FALSE))$p.value,
              error = function(e) NA_real_
            )
          }

          return(tibble::tibble(
            variable = var,
            p_unadj = p_un,
            p_adj = NA_real_,
            test_label = if (directional) "One-sided Welch t-test" else "Welch t-test",
            Notes = if (directional) paste0("One-sided: ", .ScidrDirectionLabel(df_vg[[CompVariable]], alternative)) else notes
          ))
        }

        p_un <- tryCatch(
          # formula.tools (loaded by logistf) changes as.character.formula.
          # Pass the underlying two-sided call so oneway.test sees all terms.
          stats::oneway.test(unclass(fmla(var, CompVariable)), data = df_vg,
                             var.equal = anova_method == "classical")$p.value,
          error = function(e) NA_real_
        )
        if (!is.finite(p_un)) {
          p_un <- NA_real_
          notes <- "Omnibus test unavailable. Check group sizes and within-group variation."
        }

        return(tibble::tibble(
          variable = var,
          p_unadj = p_un,
          p_adj = NA_real_,
          test_label = if (anova_method == "welch") "Welch ANOVA" else "ANOVA",
          Notes = notes
        ))
      }

      p_un <- tryCatch(
        if (k == 2 && directional) {
          .ScidrDirectedContinuousP(df_vg[[var]], df_vg[[CompVariable]], FALSE, alternative)
        } else if (k == 2) {
          ScidrObserveInference(stats::wilcox.test(fmla(var, CompVariable), data = df_vg))$p.value
        } else {
          ScidrObserveInference(stats::kruskal.test(fmla(var, CompVariable), data = df_vg))$p.value
        },
        error = function(e) NA_real_
      )

      return(tibble::tibble(
        variable = var,
        p_unadj = p_un,
        p_adj = NA_real_,
        test_label = if (k == 2 && directional) "One-sided Wilcoxon rank-sum" else if (k == 2) "Wilcoxon rank-sum" else "Kruskal-Wallis",
        Notes = if (k == 2 && directional) paste0("One-sided: ", .ScidrDirectionLabel(df_vg[[CompVariable]], alternative)) else notes
      ))
    }

    x <- as_factor_drop(df_vg[[var]])
    g <- as_factor_drop(df_vg[[CompVariable]])
    tab <- table(x, g)

    directional_binary <- !identical(alternative, "two.sided") &&
      var %in% vars_binary && nlevels(x) == 2 && nlevels(g) == 2
    if (directional_binary) {
      notes <- paste(na.omit(c(notes, paste0("Event = ", levels(x)[2], ". One-sided: ", .ScidrDirectionLabel(g, alternative)))), collapse = " ")
    }
    tst <- if (directional_binary) {
      .ScidrDirectedBinaryP(x, g, alternative, method = CatMethod)
    } else {
      ScidrCategoricalTest(tab, CatMethod, continuity_correction)
    }

    p_un <- tst$p
    test_label <- tst$label
    p_adj <- NA_real_

    if (var %in% vars_adjusted) {
      cols_cc <- c(var, CompVariable, Covariates)
      df_cc <- df[stats::complete.cases(df[, cols_cc, drop = FALSE]), , drop = FALSE]
      df_cc[[CompVariable]] <- droplevels(as_factor_drop(df_cc[[CompVariable]]))
      df_cc[[var]] <- droplevels(as_factor_drop(df_cc[[var]]))

      dropped_levels <- setdiff(lvls_all, levels(df_cc[[CompVariable]]))

      if (length(dropped_levels)) {
        notes <- paste0(
          "Adjusted analyses dropped group level(s): ",
          paste(dropped_levels, collapse = ", "),
          " (complete-case filtering on outcome + covariates)."
        )
      }

      test_label <- "Adjusted test unavailable"
      if (nlevels(df_cc[[var]]) != n_unique[[var]] || nlevels(df_cc[[CompVariable]]) < 2) {
        notes <- paste(na.omit(c(notes, "Insufficient groups or missing outcome levels after filtering.")), collapse = " ")
      } else if (nlevels(df_cc[[var]]) == 2 && binary_method == "firth") {
        p_adj <- ComparisonFirth(df_cc, fmla(var, c(CompVariable, Covariates)),
                                 df_cc[[CompVariable]], if (directional_binary) alternative else "two.sided")
        test_label <- if (directional_binary) "Firth logistic (signed root LR)" else "Firth logistic (penalized LR)"
      } else if (nlevels(df_cc[[var]]) == 2 && nrow(df_cc) >= 5) {
        gm_full <- tryCatch(
          ScidrObserveInference(stats::glm(fmla(var, c(CompVariable, Covariates)), data = df_cc, family = stats::binomial())),
          error = function(e) NULL
        )

        gm_red <- tryCatch(
          if (length(Covariates)) {
            ScidrObserveInference(stats::glm(fmla(var, Covariates), data = df_cc, family = stats::binomial()))
          } else {
            ScidrObserveInference(stats::glm(stats::as.formula(paste(btick(var), "~ 1")), data = df_cc, family = stats::binomial()))
          },
          error = function(e) NULL
        )

        problem <- LogisticProblem(gm_full)
        if (is.null(problem)) problem <- LogisticProblem(gm_red)
        if (!is.null(problem)) {
          notes <- paste(na.omit(c(notes, problem)), collapse = " ")
        } else {
          if (directional_binary) {
            p_adj <- .ScidrDirectedCoefficientP(gm_full, CompVariable, alternative)
            test_label <- "One-sided logistic regression Wald"
          } else {
            an <- tryCatch(stats::anova(gm_red, gm_full, test = "Chisq"), error = function(e) NULL)
            if (!is.null(an) && "Pr(>Chi)" %in% names(an)) {
              p_adj <- as.numeric(an$`Pr(>Chi)`[2])
              test_label <- "Logistic regression (LR)"
            }
          }
        }
      }

      if (is.na(p_adj) && nlevels(df_cc[[CompVariable]]) >= 2 &&
          nlevels(df_cc[[var]]) == n_unique[[var]] && n_unique[[var]] >= 3 &&
          MultiCatAdjusted == "multinomial_LR") {
        mlr <- multinom_lr_p(df_cc, y = var, group = CompVariable, covs = Covariates)
        p_adj <- mlr$p
        test_label <- mlr$label
      }
    }

    tibble::tibble(
      variable = var,
      p_unadj = p_un,
      p_adj = p_adj,
      test_label = test_label,
      MinExpected = if (!directional_binary && !var %in% vars_adjusted) tst$MinExpected else NA_real_,
      Notes = notes
    )
  })

  included_rows <- rep(FALSE, nrow(df))
  pdat$analysis_n <- vapply(pdat$variable, function(var) {
    covs <- if (var %in% vars_adjusted) Covariates
    complete <- stats::complete.cases(df[, c(var, CompVariable, covs), drop = FALSE])
    included_rows <<- included_rows | complete
    sum(complete)
  }, numeric(1), USE.NAMES = FALSE)
  .scidr_inference$ExcludedRows <- which(!included_rows)
  adjusted <- pdat$variable %in% vars_adjusted
  pdat$p.value <- ifelse(adjusted, pdat$p_adj, pdat$p_unadj)
  failed <- adjusted & !is.finite(pdat$p.value)
  pdat$Notes[failed] <- trimws(paste(
    dplyr::coalesce(pdat$Notes[failed], ""), "Adjusted test unavailable."
  ))
  pdat$Notes[adjusted] <- trimws(paste(
    dplyr::coalesce(pdat$Notes[adjusted], ""), "Complete cases =", pdat$analysis_n[adjusted]
  ))
  if (ShowPositiveBinaryOnLabel && length(vars_binary)) {
    for (var in vars_binary) {
      i <- match(var, pdat$variable)
      if (!grepl("Event = ", pdat$Notes[i], fixed = TRUE)) {
        pdat$Notes[i] <- trimws(paste("Event =", value_list[[var]], dplyr::coalesce(pdat$Notes[i], "")))
      }
    }
  }

  if (diagnostics) {
    df_Diagnostics <- purrr::map_dfr(Variables, function(var) {
      ComparisonDiagnostics(df, var, CompVariable, if (var %in% vars_adjusted) Covariates,
                            treat_as_continuous[[var]])
    })
    flags <- df_Diagnostics$Flags[match(pdat$variable, df_Diagnostics$Outcome)]
    flagged <- nzchar(flags)
    pdat$Notes[flagged] <- trimws(paste(dplyr::coalesce(pdat$Notes[flagged], ""), flags[flagged]))
  }

  tbl <- tbl %>%
    gtsummary::modify_table_body(
      ~ .x %>%
        dplyr::left_join(pdat, by = "variable") %>%
        dplyr::group_by(.data$variable) %>%
        dplyr::mutate(.is_main_row = dplyr::row_number() == 1) %>%
        dplyr::ungroup() %>%
        dplyr::mutate(
          p.value_fmt = dplyr::if_else(
            .data$.is_main_row,
            vapply(.data$p.value, fmt_p, character(1), digits = pDigits),
            NA_character_
          ),
          Test = dplyr::if_else(.data$.is_main_row, .data$test_label, NA_character_),
          Notes = dplyr::if_else(.data$.is_main_row, .data$Notes, NA_character_)
        )
    ) %>%
    gtsummary::modify_header(p.value_fmt ~ "**p-value**") %>%
    gtsummary::modify_header(Test ~ "**Test**") %>%
    gtsummary::modify_column_unhide(columns = c("p.value_fmt", "Test"))

  tbl <- tbl %>%
    gtsummary::modify_table_styling(
      columns = "p.value_fmt",
      rows = .data$.is_main_row & !is.na(.data$p.value) & .data$p.value < !!Pthresh,
      text_format = "bold"
    )

  df_Effects <- purrr::map_dfr(Variables, function(var) {
    covs <- if (var %in% vars_adjusted) Covariates
    keep <- stats::complete.cases(df[, c(var, CompVariable, covs), drop = FALSE])
    g <- droplevels(df[[CompVariable]][keep])
    y <- df[[var]][keep]
    k <- nlevels(g)
    two <- k == 2L
    effect <- signed <- NA_real_
    method <- "Insufficient groups"

    if (isTRUE(treat_as_continuous[[var]]) && length(covs)) {
      method <- "Adjusted effect unavailable"
      value <- adjusted_effects[[var]]
      if (length(value) && !is.na(value)) {
        effect <- abs(value)
        if (two) signed <- value
        method <- if (two) "adjusted |d| (EMM / residual SD)" else "partial Cohen's f"
      }
    } else if (k >= 2L && !treat_as_continuous[[var]]) {
      method <- "Cramer's V"
      effect <- .CramersV(table(as_factor_drop(y), g))
    } else if (two) {
      first <- g == levels(g)[1]
      n1 <- sum(first)
      n2 <- sum(!first)
      if (Parametric) {
        method <- "|d|"
        pooled <- sqrt(sum((y - stats::ave(y, g, FUN = mean))^2) / (length(y) - 2L))
        if (is.finite(pooled) && pooled > 0) {
          signed <- (mean(y[!first]) - mean(y[first])) / pooled
        }
      } else {
        method <- "|rank-biserial r|"
        if (length(unique(y)) > 1L) {
          u_first <- sum(rank(y, ties.method = "average")[first]) - n1 * (n1 + 1) / 2
          signed <- 1 - 2 * u_first / (as.double(n1) * n2)
        }
      }
      effect <- abs(signed)
    } else if (k > 2L) {
      method <- if (Parametric) "Cohen's f" else "Cohen's f on ranks"
      # The ratio of between- to within-group sums of squares is f squared.
      if (!Parametric) y <- rank(y, ties.method = "average")
      fitted <- stats::ave(y, g, FUN = mean)
      within <- sum((y - fitted)^2)
      between <- sum((fitted - mean(y))^2)
      if (isTRUE(within > 0 || between > 0)) effect <- sqrt(between / within)
    }

    tibble::tibble(variable = var, effect_size = effect, signed_effect_size = signed,
      ES_Method = method, Group1 = if (two) levels(g)[1] else NA_character_,
      Group2 = if (two) levels(g)[2] else NA_character_)
  })
  if (AddEffectSize) {
    df_Display <- df_Effects[, c("variable", "effect_size", "ES_Method")]
    if (SignedEffectSize) {
      idx <- !is.na(df_Effects$signed_effect_size)
      df_Display$effect_size[idx] <- df_Effects$signed_effect_size[idx]
      df_Display$ES_Method[idx] <- paste0(gsub("|", "", df_Display$ES_Method[idx], fixed = TRUE),
        " (", df_Effects$Group2[idx], " minus ", df_Effects$Group1[idx], ")")
    }
    tbl <- tbl %>%
      gtsummary::modify_table_body(
        ~ .x %>%
          dplyr::left_join(df_Display, by = "variable") %>%
          dplyr::mutate(
            effect_size = dplyr::if_else(.data$.is_main_row, .data$effect_size, NA_real_),
            ES_Method = dplyr::if_else(.data$.is_main_row, .data$ES_Method, NA_character_)
          )
      ) %>%
      gtsummary::modify_fmt_fun(
        effect_size ~ function(x) {
          ifelse(is.na(x), NA_character_, formatC(x, digits = EffectSizeDigits, format = "f"))
        }
      ) %>%
      gtsummary::modify_header(effect_size ~ "**Effect size**") %>%
      gtsummary::modify_header(ES_Method ~ "**ES method**") %>%
      gtsummary::modify_column_unhide(columns = c("effect_size", "ES_Method"))
  }

  if (AddPairwise && length(combos_all) > 0) {
    pw_long <- purrr::map_dfr(Variables, function(var) {
      is_cont <- isTRUE(treat_as_continuous[var])

      if (is_cont) {
        df_Pairs <- ComparisonPairs(df, var, CompVariable, Covariates, combos_all,
                                    Parametric, alternative, ancova_method)$Results
        df_Pairs$AdjustedPValue <- ComparisonAdjust(df_Pairs$PValue, PairwiseMethod)
        .scidr_inference$PairwisePValues[[length(.scidr_inference$PairwisePValues) + 1L]] <- df_Pairs
        return(tibble::tibble(variable = var, contrast_label = df_Pairs$Term,
                              p_val = df_Pairs$AdjustedPValue))
      }

      out_template <- purrr::map_dfr(combos_all, function(cp) {
        tibble::tibble(
          variable = var,
          contrast_label = pair_label(cp[1], cp[2]),
          key = pair_key(cp[1], cp[2]),
          p_val = NA_real_
        )
      })

      # Reuse the same Monte Carlo draw for the sole categorical pair.
      if (length(lvls_all) == 2) {
        out_template$p_val <- pdat$p.value[match(var, pdat$variable)]
        RecordPairwiseP(out_template, var)
        return(dplyr::select(out_template, "variable", "contrast_label", "p_val"))
      }

      if (var %in% vars_adjusted) {
        cols_cc <- c(var, CompVariable, Covariates)
        df_cc <- df[stats::complete.cases(df[, cols_cc, drop = FALSE]), , drop = FALSE]
        df_cc[[CompVariable]] <- droplevels(as_factor_drop(df_cc[[CompVariable]]))
        df_cc[[var]] <- droplevels(as_factor_drop(df_cc[[var]]))

        got <- pairwise_cat_lr(
          df_cc,
          y = var,
          group = CompVariable,
          covs = Covariates,
          combos = combos_all,
          PairwiseMethod = PairwiseMethod
        )

        return(
          out_template %>%
            dplyr::mutate(p_val = got$p_val[match(.data$key, got$key)]) %>%
            dplyr::select("variable", "contrast_label", "p_val")
        )
      }

      df_vg <- df[stats::complete.cases(df[, c(var, CompVariable), drop = FALSE]), , drop = FALSE]
      df_vg[[CompVariable]] <- droplevels(as_factor_drop(df_vg[[CompVariable]]))

      if (nlevels(df_vg[[CompVariable]]) < 2) {
        return(dplyr::select(out_template, "variable", "contrast_label", "p_val"))
      }

      out <- purrr::map_dfr(combos_all, function(cp) {
        sub <- df_vg[df_vg[[CompVariable]] %in% cp, , drop = FALSE]
        sub[[CompVariable]] <- droplevels(as_factor_drop(sub[[CompVariable]]))

        tab <- table(
          as_factor_drop(sub[[var]]),
          as_factor_drop(sub[[CompVariable]])
        )

        tst <- ScidrCategoricalTest(tab, CatMethod, continuity_correction)

        tibble::tibble(
          variable = var,
          contrast_label = pair_label(cp[1], cp[2]),
          Test = tst$label, MinExpected = tst$MinExpected,
          p_val = as.numeric(tst$p)
        )
      })

      RecordPairwiseP(out, var)
      out <- dplyr::select(out, "variable", "contrast_label", "p_val")
      if (!identical(PairwiseMethod, "none")) {
        out$p_val <- ComparisonAdjust(out$p_val, PairwiseMethod)
      }

      out
    })

    if (nrow(pw_long) > 0) {
      # Unavailable contrasts also remain requested rows in the tidy result.
      recorded <- dplyr::bind_rows(.scidr_inference$PairwisePValues)
      for (variable in unique(pw_long$variable)) {
        missing_pairs <- pw_long[pw_long$variable == variable, , drop = FALSE]
        if (nrow(recorded)) missing_pairs <- missing_pairs[!missing_pairs$contrast_label %in% recorded$Term[recorded$Outcome == variable], , drop = FALSE]
        missing_pairs$p_val <- rep(NA_real_, nrow(missing_pairs))
        RecordPairwiseP(missing_pairs, variable)
      }
      contrast_levels <- unique(pw_long$contrast_label)
      # Sequential internal column names. The user-facing label is applied later
      # via modify_header(), so these names only need to be unique and safe.
      # Avoid make.names() here: contrast labels like "3 - 1" become "X3...1",
      # and the trailing "...1" collides with tidyverse name-repair, which breaks
      # later tibble round-trips (e.g. gtsummary::as_kable_extra()).
      safe_names <- paste0("pw_", seq_along(contrast_levels))

      map_cols <- tibble::tibble(
        contrast_label = contrast_levels,
        col_safe = safe_names
      )

      pw_long <- dplyr::left_join(pw_long, map_cols, by = "contrast_label")

      pw_wide <- pw_long %>%
        dplyr::select("variable", "col_safe", "p_val") %>%
        tidyr::pivot_wider(
          id_cols = "variable",
          names_from = "col_safe",
          values_from = "p_val",
          values_fn = list(p_val = function(x) x[1])
        )

      tbl <- tbl %>%
        gtsummary::modify_table_body(
          ~ .x %>%
            dplyr::left_join(pw_wide, by = "variable") %>%
            dplyr::mutate(
              dplyr::across(
                tidyselect::all_of(setdiff(names(pw_wide), "variable")),
                ~ dplyr::if_else(.data$.is_main_row, as.numeric(.), NA_real_)
              )
            )
        )

      for (col in setdiff(names(pw_wide), "variable")) {
        lab <- map_cols$contrast_label[match(col, map_cols$col_safe)]

        # Built as `.data$pw_1` rather than `.data[["pw_1"]]`. Both select the
        # same column, but gtsummary::tbl_merge() rewrites column references
        # only in the `$` form when it suffixes names for merged tables. With
        # the `[[` form the styling rule keeps pointing at the pre-merge name,
        # and the merged table fails to print with "Column `pw_1` not found".
        # This is what MakeFacetCatComparisonTable() relies on.
        col_pronoun <- rlang::call2("$", rlang::sym(".data"), rlang::sym(col))
        rows_significant <- rlang::expr(
          .data$.is_main_row & !is.na(!!col_pronoun) & !!col_pronoun < !!Pthresh
        )

        tbl <- tbl %>%
          gtsummary::modify_fmt_fun(
            !!rlang::sym(col) ~ function(x) vapply(x, fmt_p, character(1), digits = pDigits)
          ) %>%
          gtsummary::modify_table_styling(
            columns = tidyselect::all_of(col),
            rows = !!rows_significant,
            text_format = "bold"
          ) %>%
          gtsummary::modify_header(!!rlang::sym(col) := paste0("**", lab, "**")) %>%
          gtsummary::modify_column_unhide(columns = tidyselect::all_of(col))
      }
    }
  }

  if ("Notes" %in% names(tbl$table_body)) {
    has_notes <- any(!is.na(tbl$table_body$Notes) & nzchar(tbl$table_body$Notes))

    if (ShowNotes == "never" || (ShowNotes == "auto" && !has_notes)) {
      tbl <- tbl %>%
        gtsummary::modify_column_hide(columns = "Notes")
    } else {
      tbl <- tbl %>%
        gtsummary::modify_header(Notes ~ "**Analysis notes**") %>%
        gtsummary::modify_column_unhide(columns = "Notes")

      if (NotesPosition == "last") {
        tbl <- tbl %>%
          gtsummary::modify_table_body(
            ~ .x %>% dplyr::relocate("Notes", .after = dplyr::last_col())
          )
      }

      if (NotesPosition == "after_test") {
        tbl <- tbl %>%
          gtsummary::modify_table_body(
            ~ .x %>% dplyr::relocate("Notes", .after = "Test")
          )
      }

      if (NotesPosition == "before_pairwise") {
        first_pw <- names(tbl$table_body)[grepl("^pw_", names(tbl$table_body))][1]

        if (!is.na(first_pw)) {
          tbl <- tbl %>%
            gtsummary::modify_table_body(
              ~ .x %>% dplyr::relocate("Notes", .before = tidyselect::all_of(first_pw))
            )
        } else {
          tbl <- tbl %>%
            gtsummary::modify_table_body(
              ~ .x %>% dplyr::relocate("Notes", .after = "Test")
            )
        }
      }
    }
  }

  categorical_method <- switch(
    CatMethod,
    auto = "chi-square or Fisher test, selected from expected counts",
    chisq = "Pearson chi-square test",
    fisher = "Fisher test (simulated for tables larger than 2 by 2)"
  )

  continuous_method <- if (is.null(Covariates)) {
    if (Parametric) {
      if (anova_method == "welch") "Welch t-test or Welch ANOVA" else "Welch t-test or classical ANOVA"
    } else {
      "Wilcoxon rank-sum test (two groups) or Kruskal-Wallis test (more than two groups)"
    }
  } else if (ancova_method == "classical") {
    "Type II ANCOVA"
  } else if (ancova_method == "HC3") {
    "HC3 robust Type II ANCOVA comparing adjusted means (Satterthwaite degrees of freedom for single contrasts, approximate Hotelling F for joint tests)"
  } else {
    "HC3 robust Type II ANCOVA comparing adjusted means even when medians are displayed"
  }

  categorical_method <- if (is.null(Covariates)) {
    categorical_method
  } else if (MultiCatAdjusted == "none") {
    "logistic likelihood-ratio test for binary outcomes; multicategory outcomes are not adjusted"
  } else {
    "logistic likelihood-ratio test for binary outcomes or multinomial likelihood-ratio test for multicategory outcomes"
  }

  if (!is.null(Covariates) && binary_method == "firth") {
    categorical_method <- sub("logistic likelihood-ratio", "Firth penalized logistic likelihood-ratio", categorical_method)
  }
  methods_note <- paste0(
    "p-values use ", continuous_method,
    " for continuous outcomes and ", categorical_method,
    " for categorical outcomes."
  )

  if (!is.null(Covariates)) {
    methods_note <- paste(methods_note, "Summaries use available observations. Models use complete cases per outcome.")
    if (alternative != "two.sided") methods_note <- paste(methods_note,
      if (binary_method == "firth") "Directional binary tests use signed root penalized likelihood ratios." else "Directional binary tests use logistic Wald contrasts.")
  }
  if (alternative != "two.sided" && is.null(Covariates)) {
    methods_note <- paste(methods_note, "Directional binary comparisons use one-sided proportion or Fisher tests.")
  }
  if (AddPairwise) {
    pairwise_phrase <- if (PairwiseMethod == "none") {
      "unadjusted"
    } else {
      paste0(PairwiseMethod, "-adjusted")
    }
    methods_note <- paste0(
      methods_note,
      " Pairwise p-values are ", pairwise_phrase, " within outcome."
    )
  }

  cap <- sprintf(
    "Comparison by %s (values: %s).",
    group_label,
    if (ParametricDisplay) "mean (SD)" else "median [IQR]"
  )

  if (length(covariate_labels)) {
    cap <- paste0(
      cap,
      if (MultiCatAdjusted == "none") " Except for multicategory outcomes, p-values adjusted for " else " p-values adjusted for ",
      paste(covariate_labels, collapse = ", "),
      "."
    )
  }

  if (AddPairwise) {
    cap <- paste0(
      cap,
      " Pairwise p-values are ", pairwise_phrase, " within outcome."
    )
  }

  if (addQ) {
    # Category levels and missingness rows repeat the underlying main p-value.
    # Only valid main-row tests belong to the FDR family.
    valid_main <- tbl$table_body$.is_main_row &
      is.finite(tbl$table_body$p.value) &
      tbl$table_body$p.value >= 0 & tbl$table_body$p.value <= 1
    q_values <- rep(NA_real_, nrow(tbl$table_body))
    q_values[valid_main] <- stats::p.adjust(
      tbl$table_body$p.value[valid_main], method = "fdr"
    )

    tbl <- tbl %>%
      gtsummary::modify_table_body(
        ~ .x %>%
          dplyr::mutate(q.value = q_values) %>%
          dplyr::relocate("q.value", .after = "p.value_fmt")
      ) %>%
      gtsummary::modify_header(q.value ~ "**q-value**") %>%
      gtsummary::modify_fmt_fun(
        q.value ~ function(x) vapply(x, fmt_p, character(1), digits = pDigits)
      ) %>%
      gtsummary::modify_column_unhide(columns = "q.value") %>%
      gtsummary::modify_footnote(
        q.value ~ "Benjamini-Hochberg false discovery rate correction across valid main outcome tests; excludes missing tests and pairwise comparisons."
      ) %>%
      gtsummary::modify_table_styling(
        columns = "q.value",
        rows = .data$.is_main_row & !is.na(.data$q.value) & .data$q.value < !!Pthresh,
        text_format = "bold"
      )
  }

  if (diagnostics) tbl$Diagnostics <- df_Diagnostics
  tbl %>%
    gtsummary::modify_footnote(
      p.value_fmt ~ methods_note,
      Test ~ methods_note
    ) %>%
    gtsummary::modify_caption(cap)
}
