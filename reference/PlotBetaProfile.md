# Plot standardized beta profiles across continuous predictors

Fit a separate linear regression model for each predictor and plot the
standardized coefficients and 95% confidence intervals for one outcome.

## Usage

``` r
PlotBetaProfile(
  data,
  predictor_vars,
  outcome_var,
  covariates = NULL,
  VariableCategories = NULL,
  Sort = c("original", "pvalue", "fdr", "effect", "within_category_pvalue",
    "within_category_effect"),
  adjust_method = "fdr",
  Alpha = 0.05,
  Relabel = TRUE,
  codebook = NULL,
  RemoveXAxisLabels = TRUE,
  InteractiveLabels = TRUE,
  Pthresh = 0.05,
  PVar = "PValue",
  AdjustMethod = lifecycle::deprecated(),
  CategoryColumn = "Category"
)
```

## Arguments

- data:

  A data frame containing the outcome, predictors, and covariates.
  Ordered predictors and outcomes use level ranks (1, 2, 3, ...).

- predictor_vars:

  Nonempty character vector of numeric predictor names.

- outcome_var:

  Character string naming a numeric continuous outcome.

- covariates:

  Optional character vector of covariate names. Covariates are included
  without automatic standardization.

- VariableCategories:

  A codebook with a `Variable` column, a vector named by variable, or a
  vector in the same order as the requested variables.

- Sort:

  Variable ordering. One of `"original"`, `"pvalue"`, `"fdr"`,
  `"effect"`, `"within_category_pvalue"`, or `"within_category_effect"`.

- adjust_method:

  Method for `Results$AdjustedPValue` and the tooltip. `FDR` always uses
  BH.

- Alpha:

  Numeric significance threshold recorded in the returned metadata.
  Significance does not control plot color.

- Relabel:

  Logical. If `TRUE`, display labels are resolved from the supplied
  codebook, then variable label attributes, with variable names as the
  fallback.

- codebook:

  Optional data frame containing `Variable` and `Label`.

- RemoveXAxisLabels:

  Logical. If `TRUE`, x-axis labels are hidden.

- InteractiveLabels:

  Logical. If `TRUE`, the point layer contains a `text` aesthetic for
  `plotly::ggplotly(..., tooltip = "text")`.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

- AdjustMethod:

  Deprecated. Use `adjust_method`.

- CategoryColumn:

  Column in the codebook used to color the points. Defaults to
  `"Category"`. Use `"Subcategory"` for the biomarker examples.

## Value

A named list with four elements:

- `Plot`:

  A ggplot object showing standardized betas and 95% CIs.

- `ResultsTable`:

  A tibble with one successfully analyzed predictor per row and columns
  `Variable`, `Label`, `Category`, `Beta`, `SE`, `CILow`, `CIHigh`,
  `PValue`, `FDR`, `N`, `R`, `AdjustedR`, and `Tooltip`.

- `Results`:

  Model estimates, raw and adjusted p-values and model status.

- `Metadata`:

  A named list describing the outcome, requested and analyzed
  predictors, covariates, adjustment method, alpha threshold, sorting
  mode, confidence level, and number of fitted models.

## Interpreting the coefficients

A beta of 0.35 means that a one standard deviation increase in the
predictor is associated with a 0.35 standard deviation increase in the
outcome, holding the specified covariates constant. Only the predictor
and outcome are standardized. Check `ResultsTable$N` because each model
uses its own complete observations.

Each model includes one predictor and the covariates. Use
[`MultivariableRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MultivariableRegressionTable.md)
to adjust for the other predictors as well.

## Choosing a plot

Use
[`PlotZScore()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotZScore.md)
to compare mean biomarker levels between groups. Use `PlotBetaProfile()`
to see how each biomarker is associated with a continuous outcome, such
as blood pressure, with or without adjusting for age and sex.

Use this function to group predictors by category and sort within each
category. If you already ran
[`PlotVolcanoEffects()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotVolcanoEffects.md)
for a continuous outcome, pass that result to
[`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md)
to plot its estimates and intervals without refitting. With the same
data and covariates, the default continuous volcano model uses the same
standardization.

## Choosing a p-value

In `Results`, `PValue` is the raw p-value, `PValueFDR` uses the
Benjamini-Hochberg correction and `AdjustedPValue` uses `adjust_method`.
The `FDR` column in `ResultsTable` always uses Benjamini-Hochberg.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## See also

[See full
example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html)

[`PlotVolcanoEffects()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotVolcanoEffects.md),
[`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md),
[`MultivariableRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MultivariableRegressionTable.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Predictors <- c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7")

# Unadjusted
unadjusted <- PlotBetaProfile(
  data = df_All,
  predictor_vars = vars_Predictors,
  outcome_var = "AXL"
)
unadjusted$Plot


# Adjusted
adjusted <- PlotBetaProfile(
  data = df_All,
  predictor_vars = vars_Predictors,
  outcome_var = "AXL",
  covariates = c("age", "sex")
)
adjusted$ResultsTable
#> # A tibble: 8 × 13
#>   Variable Label Category    Beta     SE   CILow  CIHigh   PValue      FDR     N
#>   <chr>    <chr> <chr>      <dbl>  <dbl>   <dbl>   <dbl>    <dbl>    <dbl> <int>
#> 1 Ferritin Ferr… NA        0.571  0.0466  0.480   0.663  1.31e-28 1.05e-27   322
#> 2 Calbind… Calb… NA        0.556  0.0476  0.462   0.650  1.78e-26 7.13e-26   322
#> 3 Cortisol Cort… NA        0.125  0.0553  0.0162  0.234  2.44e- 2 2.81e- 2   322
#> 4 Insulin  Insu… NA        0.411  0.0521  0.309   0.514  4.62e-14 1.23e-13   322
#> 5 Adipone… Adip… NA        0.0813 0.0556 -0.0281  0.191  1.45e- 1 1.45e- 1   322
#> 6 Leptin   Lept… NA       -0.144  0.0639 -0.270  -0.0186 2.46e- 2 2.81e- 2   322
#> 7 Fibrino… Fibr… NA        0.160  0.0575  0.0472  0.273  5.61e- 3 1.12e- 2   322
#> 8 MMP7     Matr… NA        0.147  0.0556  0.0380  0.257  8.46e- 3 1.35e- 2   322
#> # ℹ 3 more variables: R <dbl>, AdjustedR <dbl>, Tooltip <chr>
adjusted$Results[c("Predictor", "PValue", "PValueFDR", "AdjustedPValue")]
#> # A tibble: 8 × 4
#>   Predictor     PValue PValueFDR AdjustedPValue
#>   <chr>          <dbl>     <dbl>          <dbl>
#> 1 Ferritin    1.31e-28  1.05e-27       1.05e-27
#> 2 Calbindin   1.78e-26  7.13e-26       7.13e-26
#> 3 Cortisol    2.44e- 2  2.81e- 2       2.81e- 2
#> 4 Insulin     4.62e-14  1.23e-13       1.23e-13
#> 5 Adiponectin 1.45e- 1  1.45e- 1       1.45e- 1
#> 6 Leptin      2.46e- 2  2.81e- 2       2.81e- 2
#> 7 Fibrinogen  5.61e- 3  1.12e- 2       1.12e- 2
#> 8 MMP7        8.46e- 3  1.35e- 2       1.35e- 2

# Categories and within-category sorting
categorized <- PlotBetaProfile(
  data = df_All,
  predictor_vars = vars_Predictors,
  outcome_var = "AXL",
  covariates = c("age", "sex"),
  VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory",
  Sort = "within_category_pvalue"
)
categorized$Plot
```
