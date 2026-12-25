# Compare categorical variables using chi-squared tests

Test whether the distribution of one categorical variable differs across
levels of another. The plot shows Cramer's V for each pair.

## Usage

``` r
PlotChiSqCovar(
  data,
  predictor_vars,
  outcome_vars,
  covariates = NULL,
  Relabel = TRUE,
  Ordinal = NULL,
  min_n = 4,
  Data = lifecycle::deprecated(),
  xVars = lifecycle::deprecated(),
  yVars = lifecycle::deprecated(),
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  IncludeTrendSymbol = FALSE,
  covars = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  continuity_correction = TRUE
)
```

## Arguments

- data:

  A data.frame containing the dataset.

- predictor_vars:

  Character vector of x-axis categorical variables.

- outcome_vars:

  Names of categorical variables on the y-axis. Pass `NULL` explicitly
  to reuse `predictor_vars`.

- covariates:

  Optional categorical columns required to be nonmissing. These columns
  restrict the sample. They do not stratify or adjust the test.

- Relabel:

  Logical; whether to use variable labels (sjlabelled) in the plot.

- Ordinal:

  Set to TRUE to include ordered factors or FALSE to exclude them.

- min_n:

  Minimum number of complete observations required for a tested
  association.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- xVars:

  **Deprecated** (since 19.15.0). Use `predictor_vars` instead.

- yVars:

  **Deprecated** (since 19.15.0). Use `outcome_vars` instead.

- fdr_scope:

  Use `"matrix"` across all tests, `"per_outcome"` across predictors for
  each y-axis outcome, or `"per_predictor"` across outcomes for each
  x-axis predictor.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- covars:

  **Deprecated** (since 19.15.0). Use `covariates` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

- TreatOrdinalAs:

  Compare counts across levels. The chi-squared test does not test for
  an ordered trend. Options are `"Categorical"`, `"Exclude"`. Supply
  only one ordinal option.

- continuity_correction:

  Apply Yates' correction to two-by-two chi-squared p-values (default
  `TRUE`). This does not affect Cramer's V or Fisher's exact test. Use
  the same setting when comparing functions.

## Value

A list with:

- p:

  ggplot for unadjusted p-values

- pvaltable:

  wide table of unadjusted p-values

- p_FDR:

  ggplot for FDR-adjusted p-values

- pvaltable_FDR:

  wide table of FDR-adjusted p-values

- Results:

  One row per requested pair with the sample size, p-value, Cramer's V
  and the smallest expected cell count (`MinExpected`) for tested pairs.

## Details

For example, to compare diagnosis by sex, each participant contributes
to one cell of the diagnosis by sex table. If you include study site in
`covariates`, participants missing site are excluded. The test still
pools the sites. Use a regression model to adjust for study site.

Categorical input safeguards apply to categorical `predictor_vars`,
`outcome_vars`, and `covariates`. Numeric columns are converted locally
to factors, with a warning, only when all observed values are finite
whole-number codes and there are at most 10 distinct non-missing values.
Other numeric inputs error: explicitly convert the column to a factor
first if categorical treatment is intended (for example,
`df_All$cohort <- factor(df_All$cohort)`). Few unique values alone do
not establish categorical meaning. Factors, character columns, and
logical columns are accepted; more than 10 observed categories warn and
continue. Entirely missing columns produce unavailable statistical
requests; unsupported types error. Caller data are unchanged, and
existing restrictions on the required number of groups still apply.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## Interpreting the test

P-values use
[`stats::chisq.test()`](https://rdrr.io/r/stats/chisq.test.html) with
the selected continuity correction for two-by-two tables. Cramer's V
uses the uncorrected Pearson statistic for the same complete
observations. If expected counts are small, the chi-squared
approximation may be inaccurate. Review `Results$MinExpected` and
consider Fisher's exact test for sparse tables.

## Reading the plot

- **Rows** show categorical outcomes.

- **Columns** show categorical predictors.

- **Color** shows Cramer's V, the strength of association.

- **Shape and size** indicate the significance category. Size increases
  with minus log10 of the p-value up to 5.

- **Missing cells**. Self-comparisons are omitted. Check the contingency
  table if a test is unavailable.

## See also

[`PlotAnovaRelationshipsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnovaRelationshipsMatrix.md),
[`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md)

## Examples

``` r
# Compare recorded symptoms across sites and treatment groups
set.seed(12)
df_Study <- data.frame(
  Site = factor(rep(c("East", "West", "North"), each = 120)),
  Treatment = factor(rep(c("Active", "Placebo"), 180))
)
df_Study$Fatigue <- factor(rbinom(360, 1, 0.4))
df_Study$Headache <- factor(rbinom(360, 1, 0.25))
df_Study$Nausea <- factor(rbinom(360, 1, ifelse(df_Study$Treatment == "Active", 0.5, 0.2)))
fit <- PlotChiSqCovar(
  data = df_Study, predictor_vars = c("Site", "Treatment"),
  outcome_vars = c("Fatigue", "Headache", "Nausea")
)
fit$p_FDR

fit$pvaltable
#> # A tibble: 2 × 4
#>   XVar      Fatigue Headache       Nausea
#>   <chr>       <dbl>    <dbl>        <dbl>
#> 1 Site        0.609    0.952 0.855       
#> 2 Treatment   0.591    1     0.0000000759
```
