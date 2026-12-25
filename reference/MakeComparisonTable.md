# Make comparison table with covariate adjustment, effect sizes, and pairwise contrasts

This wrapper around Daniel Sjoberg and colleagues' `gtsummary` package
summarizes a cohort or compares independent groups. With `group_var`,
the function selects a test for each row based on the outcome type,
number of groups, covariates and requested method. Use
`covariates = c("age", "sex")` to adjust the comparisons and
`AddEffectSize = TRUE` to display effect sizes. Group summaries describe
the observed data. Each adjusted model uses its own complete cases.

## Usage

``` r
MakeComparisonTable(
  data,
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
  continuity_correction = FALSE
)
```

## Arguments

- data:

  A data frame.

- group_var:

  Character scalar naming the grouping variable.

- variables:

  Character vector of variables to summarize.

- ...:

  Optional additional variable names supplied individually.

- covariates:

  Optional character vector of covariates for adjusted models.

- value_digits:

  Number of digits for descriptive statistics.

- p_digits:

  Number of digits for p-values.

- AddEffectSize:

  Show effect sizes in the table. Changing this option leaves the
  statistics in `$Results` unchanged.

- effect_size_digits:

  Number of digits for effect sizes.

- AddPairwise:

  Logical; add pairwise comparison columns.

- PairwiseMethod:

  Within-outcome adjustment for valid pairwise tests. Pairwise columns,
  bolding and pairwise `Significant` flags use this method and
  `Pthresh`. `PVar` controls the main tests. `PValue` retains the
  original test, `AdjustedPValue` the displayed correction and
  `PValueFDR` separate BH values. Use `"none"` to show uncorrected
  pairwise p-values.

- Parametric:

  Logical. Choose mean or rank tests without covariates. With covariates
  this sets the default display only.

- alternative:

  Hypothesis alternative. Defaults to `"two.sided"`. For a two-level
  group factor, `"greater"` tests whether the second factor level is
  greater than the first; `"less"` tests the reverse. Directional
  hypotheses should be chosen before inspecting the data.

- ParametricDisplay:

  Logical; display continuous summaries as mean (SD). If `FALSE`,
  display the median and interquartile range (IQR). Defaults to
  `Parametric`.

- IncludeOverallN:

  Logical; add N column.

- IncludeMissing:

  Logical; include missing rows in summaries.

- suppress_warnings:

  Logical; suppress selected gtsummary warnings.

- Referent:

  Optional reference group. When specified, contrasts use comparison
  minus referent, as in
  [`MakePairwiseHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/MakePairwiseHeatmap.md).
  One-sided hypotheses still follow factor order. With no referent,
  two-sided pairs retain the order of the factor levels.

- IncludeOverallStats:

  Logical; add overall summary column.

- ShowPositiveBinaryOnLabel:

  Logical; for binary variables, show only the second factor level
  (larger numeric value or TRUE), the event used for directional tests.
  Set to FALSE to display both levels.

- CatMethod:

  For two-sided unadjusted categorical comparisons, `"auto"` selects
  Fisher's test when any expected count is below five. Otherwise it uses
  Pearson's chi-squared test. Choose `"chisq"` or `"fisher"` to override
  this rule. Fisher's test is exact for two-by-two tables and simulated
  for larger tables. Check `Test` and `MinExpected` in `Results`.

- MultiCatAdjusted:

  Adjusted multicategory method. Currently `"multinomial_LR"` or
  `"none"`.

- ShowNotes:

  Whether to show the Analysis notes column. One of `"auto"`,
  `"always"`, or `"never"`.

- NotesPosition:

  Analysis notes column position. One of `"last"`, `"after_test"`, or
  `"before_pairwise"`.

- Relabel:

  Logical; if TRUE (default), use attached variable labels.

- TreatOrdinalAs:

  How ordinal variables are treated: `"Categorical"`, `"Continuous"`,
  `"Both"`, or `"Exclude"`.

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

- CompVariable:

  **Deprecated** (since 19.15.0). Use `group_var` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

- Covariates:

  **Deprecated** (since 19.15.0). Use `covariates` instead.

- ValueDigits:

  **Deprecated** (since 19.15.0). Use `value_digits` instead.

- pDigits:

  **Deprecated** (since 19.15.0). Use `p_digits` instead.

- EffectSizeDigits:

  **Deprecated** (since 19.15.0). Use `effect_size_digits` instead.

- addQ:

  Logical; add Benjamini-Hochberg FDR q-values across valid main outcome
  tests. Defaults to `FALSE`. Uses the reported main p-values, including
  covariate adjustment when applicable. Missing tests are excluded.
  Q-values appear only on main outcome rows, with values below `Pthresh`
  bolded independently of p-values. Pairwise columns are unchanged.
  Summary-only tables omit q-values.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  Choose `"PValue"` for raw main tests or `"PValueFDR"` for
  Benjamini–Hochberg (BH) adjustment across testable outcomes.
  `addQ = TRUE` displays the q-value column. `PairwiseMethod` controls
  comparisons within each outcome separately.

- continuous_vars:

  Optional names of numeric outcomes to treat as continuous even when
  only two distinct values are observed.

- id_var:

  Optional participant ID column name. Rejects missing or repeated IDs
  when supplied.

- fisher_seed:

  Local random seed for simulated Fisher tests on larger tables (10,000
  replicates). Use NULL to follow the caller's random stream.

- anova_method:

  Unadjusted parametric comparisons with three or more groups use
  `"welch"` by default. Use `"classical"` for pooled ANOVA.

- ancova_method:

  Adjusted continuous inference. Use `"HC3"` for robust inference with
  small-sample contrast degrees of freedom, `"classical"` for ordinary
  Type II ANCOVA, or `"HC3_residual"` for the previous HC3 tests
  (residual degrees of freedom for two-sided tests and normal one-sided
  tests).

- binary_method:

  Adjusted binary models use `"standard"` maximum likelihood or
  `"firth"` penalized likelihood via the optional logistf package. Firth
  tests use penalized likelihood ratios and signed roots for directional
  tests. Select the method in advance. No automatic fallback.

- diagnostics:

  Include group-level `Diagnostics` and flag concerns in analysis notes.
  Flags include fewer than 10 complete observations, 20% exclusions or a
  10 percentage point gap, a twofold SD ratio, absolute standardized
  third moment of at least 1.5, observations beyond three IQRs from
  either quartile, observed or expected cells below five, and group
  indicator R-squared of at least 0.9 on the covariates. These are
  screening heuristics. SD and skew describe observed outcomes among
  complete cases.

- log_vars:

  Optional names of strictly positive continuous outcomes. Use their
  natural logs throughout summaries, diagnostics, tests and effect
  sizes. This changes the estimand. Choose the scale before looking at
  results. Nonpositive or infinite values cause an error. Missing values
  stay missing.

- SignedEffectSize:

  If `TRUE`, show signed two-group effects where available. Positive
  values indicate higher values or ranks in the second factor level.
  Cramer's V and Cohen's f are always unsigned.

- continuity_correction:

  Apply Yates' correction to two-by-two chi-squared p-values (default
  `FALSE`). This does not affect Cramer's V or Fisher's exact test. Use
  the same setting when comparing functions.

## Value

Print `comparison` to see the table. Use `comparison$Results` for
estimates, p-values and test status. Check `comparison$Diagnostics` for
counts, exclusions and flags by outcome and group.
`comparison$Metadata$Failed` records unavailable tests.

Diagnostics are on by default for group comparisons. Summary-only calls,
including a grouping variable with just one retained level, return
before this component is added.

## Details

Continuous variables are numeric variables with more than two unique
non-missing values. Numeric variables with exactly two unique values are
treated as dichotomous categorical variables unless listed in
`continuous_vars`. Comparisons assume independent participants. For
repeated measures use a paired or longitudinal analysis. Summaries use
available observations while each adjusted model uses its own complete
cases. Failed adjusted tests return missing p-values and are excluded
from BH correction. Binary logistic models fitted by maximum likelihood
are checked for complete and quasi-complete separation by linear
programming.

For three or more independent groups, parametric comparisons use Welch
ANOVA by default. With covariates the default is an HC3 Wald test of the
group effect. Single contrasts use approximate Satterthwaite degrees of
freedom obtained by matching the first two moments of the HC3 variance
under a homoskedastic normal working model. Joint tests use an
approximate Hotelling F with a scaled Wishart approximation matching the
total variance of the standardized HC3 covariance under the same working
model. These are approximate tests for independent rows. Effect sizes
retain their usual pooled or model-based definitions.

Diagnostics do not choose a test or remove observations. Review the
outcome scale and group distributions before interpreting means.
Consider a prespecified log scale for positive multiplicative outcomes,
or rank tests for distributional questions. Different spreads can affect
ranks even with equal medians. Investigate exclusions and perform
sensitivity analyses when missingness may depend on the outcome. Small
samples and limited overlap can leave a study underpowered.

For parametric continuous outcomes, effect sizes are reported as
absolute Cohen's d for two-group comparisons and Cohen's f for omnibus
comparisons involving more than two groups. With covariates, two-group
Cohen's d uses the estimated marginal mean difference divided by the
model residual standard deviation, and multi-group Cohen's f is
calculated from the Type II ANCOVA group effect. These effect-size
scales are not numerically equivalent.

For unadjusted nonparametric continuous outcomes, two-group Wilcoxon
rank-sum comparisons report absolute rank-biserial correlation, while
Kruskal-Wallis comparisons with more than two groups report Cohen's f on
pooled average ranks: sqrt(epsilon_R^2 / (1 - epsilon_R^2)), where
epsilon_R^2 = H / (n - 1). It describes separation on ranks, whereas
ordinary Cohen's f describes separation on the analyzed measurement
scale. Perfect rank separation returns Inf; undefined estimates return
NA.

Rank-biserial correlation and Cramer's V retain their own scales;
neither should be interpreted using Cohen's d magnitude thresholds.
Effect sizes reported using different methods are not directly
comparable numerically.

Binary categorical outcomes with covariates are tested using logistic
regression likelihood-ratio tests. Multicategory categorical outcomes
with covariates are tested using multinomial likelihood-ratio tests.

Pairwise comparisons preserve non-standard group labels and variable
names.

Categorical input safeguards apply to `group_var`. Numeric columns are
converted locally to factors, with a warning, only when all observed
values are finite whole-number codes and there are at most 10 distinct
non-missing values. Other numeric inputs error: explicitly convert the
column to a factor first if categorical treatment is intended (for
example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values
alone do not establish categorical meaning. Factors, character columns,
and logical columns are accepted; more than 10 observed categories warn
and continue. Entirely missing columns produce unavailable statistical
requests; unsupported types error. Caller data are unchanged, and
existing restrictions on the required number of groups still apply.

## Reading the results

`Estimate`, `ConfLow` and `ConfHigh` describe the original test where
available. For example, the two-sided Welch test reports the first group
mean minus the second. The separate `effect_size` column gives the
absolute effect. `signed_effect_size` uses the second group minus the
first, regardless of `Referent`. See `Group1`, `Group2` and `ES_Method`
for the order and method. If the levels are Control and Treatment, a
signed d of -0.5 means the treatment mean is half a standard deviation
lower. With covariates, the difference is adjusted and the standard
deviation comes from the model. Cramer's V describes the observed counts
in the analysis sample, even when the p-value comes from a regression
model. It uses Pearson's chi-squared statistic without a continuity or
small-sample bias correction.

## Group comparisons

Use `AddEffectSize` to include effect sizes and `AddPairwise` to compare
individual groups. Set `Referent` to limit comparisons to one reference
group. `PairwiseMethod` controls adjustment within each outcome.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

[`gtsummary::tbl_summary()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_summary.html)
creates the descriptive table. Depending on the analysis, adjusted tests
use `car`, `sandwich`, `nnet` or `logistf`. Pairwise contrasts use
`emmeans`.

Sjoberg D, Whiting K, Curry M, Lavery J, Larmarange J (2021).
Reproducible Summary Tables with the gtsummary Package. The R Journal,
13(1), 570-580.
[doi:10.32614/RJ-2021-053](https://doi.org/10.32614/RJ-2021-053)

Fox J, Weisberg S (2019). An R Companion to Applied Regression, Third
edition. Sage, Thousand Oaks CA.

Zeileis A (2004). Econometric Computing with HC and HAC Covariance
Matrix Estimators. Journal of Statistical Software, 11(10), 1-17.
[doi:10.18637/jss.v011.i10](https://doi.org/10.18637/jss.v011.i10)

Lenth R, Piaskowski J (2026). emmeans: Estimated Marginal Means, aka
Least-Squares Means. R package version 2.0.3.
[doi:10.32614/CRAN.package.emmeans](https://doi.org/10.32614/CRAN.package.emmeans)

Venables WN, Ripley BD (2002). Modern Applied Statistics with S, Fourth
edition. Springer, New York. ISBN 0-387-95457-0.
[doi:10.1007/978-0-387-21706-2](https://doi.org/10.1007/978-0-387-21706-2)

Heinze G, Ploner M, Jiricka L, Steiner G (2025). logistf: Firth's
Bias-Reduced Logistic Regression. R package version 1.26.1.
[doi:10.32614/CRAN.package.logistf](https://doi.org/10.32614/CRAN.package.logistf)

## See also

[See full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html)

[`ApplyFDRCorrection()`](https://rdastgh1.github.io/SciDataReportR/reference/ApplyFDRCorrection.md),
[`MakePairwiseHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/MakePairwiseHeatmap.md),
[`CreateStatisticsTable()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateStatisticsTable.md),
[`CreateSummaryTable()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateSummaryTable.md)

## Examples

``` r
library(dplyr)

data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

vars_Biomarkers <- c("AXL", "Adiponectin")
comparison <- MakeComparisonTable(
  data = df_All, group_var = "Diagnosis",
  variables = vars_Biomarkers, addQ = TRUE
)
comparison


  
Comparison by Diagnosis (values: mean (SD)).

  
Characteristic
```
