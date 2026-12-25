# Plot regression estimates and confidence intervals

Plot estimates and confidence intervals from
[`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)
or a continuous-outcome
[`PlotVolcanoEffects()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotVolcanoEffects.md)
analysis. The forest plot uses the estimates and units from the original
analysis.

## Usage

``` r
PlotForestFromTable(
  UnivariateRegressionTables,
  p_size = 2,
  Flip = FALSE,
  PVar = "PValue",
  Pthresh = 0.05,
  show_interaction_p = FALSE,
  facet_scales = c("fixed", "free", "free_x", "free_y"),
  xlim = NULL,
  simple = FALSE,
  codebook = NULL,
  top_n = NULL,
  SignificantOnly = FALSE,
  variables = NULL,
  TopN = lifecycle::deprecated(),
  pSize = lifecycle::deprecated()
)
```

## Arguments

- UnivariateRegressionTables:

  The result from
  [`PlotVolcanoEffects()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotVolcanoEffects.md)
  for a continuous outcome, its `ResultsTable`, or the full list
  returned by
  [`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)
  or its `Results` data frame. To filter or reorder terms, edit
  `Results` before plotting. Required columns are `OutcomeLabel`,
  `TermLabel`, `Estimate`, `ConfLow`, `ConfHigh`, and `PValue`
  (`Significant` and `ReferenceValue` are recomputed if absent). Lists
  created by older package versions (without a `Results` element) are
  still supported.

- p_size:

  Numeric. Size of the points in the plot. Default is 2.

- Flip:

  Logical. If `FALSE`, outcomes are facets and predictors/terms are
  rows. If `TRUE`, predictors/terms are facets and outcomes are rows.

- PVar:

  Use `"PValue"` or `"PValueFDR"` for point highlighting and filtering.
  Supply a table that already contains the chosen values. For
  [`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md),
  request a nonempty BH family when fitting, for example
  `fdr_scope = "matrix"`. The forest plot uses the supplied p-values.

- Pthresh:

  Significance cutoff, default 0.05, applied per estimate.

- show_interaction_p:

  Annotate interaction p-values when Interaction rows are present;
  simple slopes are displayed side by side by level.

- facet_scales:

  Facet scales: "fixed", "free", "free_x", or "free_y".

- xlim:

  Optional two-element x-axis display range; estimates are retained.

- simple:

  Logical. Plot a flat table with Variable, Estimate, ConfLow and
  ConfHigh around zero.

- codebook:

  Optional labels for simple effects.

- top_n, SignificantOnly, variables:

  Select by smallest PVar, significance or predictor names. Continuous
  volcano objects and ResultsTable are accepted directly.

- TopN:

  Deprecated. Use `top_n`.

- pSize:

  Deprecated. Use `p_size`.

## Value

A ggplot object representing the forest plot.

## Details

Points show estimates and horizontal lines show confidence intervals.
The null value is 0 for regression coefficients and 1 for odds ratios
and hazard ratios. Keep `EffectType` when combining model results.

## Grouped inputs

Group levels are dodged within rows and coloured with SciDataPalette;
nonsignificant estimates have reduced opacity. A named list of Results
tables or regression outputs is bound using list names as Group labels.
Facet labels wrap at 25 characters.

## See also

[See full
example](https://rdastgh1.github.io/SciDataReportR/articles/PlotForestFromTable.html)

[`PlotVolcanoEffects()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotVolcanoEffects.md),
[`PlotBetaProfile()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotBetaProfile.md),
[`MultivariableRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MultivariableRegressionTable.md)

## Examples

``` r
# \donttest{
data(SampleData)
data(SampleVariableTypes)

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

# Several predictors screened against several outcomes
urt <- MakeUnivariateRegressionTable(
  data = df_All,
  outcome_vars = c("AXL", "tau", "p_tau", "Ferritin"),
  predictor_vars = c("age", "sex", "Adiponectin", "Cortisol", "Insulin"),
  fdr_scope = "matrix"
)

PlotForestFromTable(urt)


# One panel per predictor instead
PlotForestFromTable(urt, Flip = TRUE)


# BH adjustment across all models
PlotForestFromTable(urt, PVar = "PValueFDR")


# Standardized estimates
urt_Std <- MakeUnivariateRegressionTable(
  data = df_All,
  outcome_vars = c("AXL", "tau", "p_tau", "Ferritin"),
  predictor_vars = c("age", "sex", "Adiponectin", "Cortisol", "Insulin"),
  standardize = TRUE
)
PlotForestFromTable(urt_Std)


# A binary outcome: odds ratios
urt_Logistic <- MakeUnivariateRegressionTable(
  data = df_All,
  outcome_vars = "Diagnosis",
  predictor_vars = c("age", "sex", "AXL", "tau", "p_tau")
)
PlotForestFromTable(urt_Logistic)

# }
```
