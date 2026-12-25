# Partial Regression Plot

Generate a partial regression plot for a specified independent and
dependent variable while adjusting for covariates. In addition to the
figure, key parameters such as the correlation method, whether
relabeling was used, the covariates, R-squared, p-value, and sample size
are returned.

## Usage

``` r
PlotPartialRegressionScatter(
  data,
  IndepVar,
  DepVar,
  covariates = NULL,
  Relabel = TRUE,
  DataFrame = lifecycle::deprecated(),
  Covariates = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue"
)
```

## Arguments

- data:

  The dataset to use.

- IndepVar:

  A string specifying the independent variable. Ordered measurements use
  level ranks (1, 2, 3, ...).

- DepVar:

  A string specifying the dependent variable.

- covariates:

  A character vector of covariate names for adjustment. Defaults to
  NULL.

- Relabel:

  Logical indicating whether to use labelled names from the data (using
  sjlabelled::get_label). Defaults to TRUE.

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Covariates:

  **Deprecated** (since 19.15.0). Use `covariates` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

## Value

A list containing:

- plot:

  A ggplot2 object representing the partial regression plot.

- method:

  The correlation method (as provided).

- Relabel:

  Logical; whether relabeling was applied.

- Covariates:

  The vector of covariates.

- r2:

  The R-squared of the partial regression model.

- p_value:

  The p-value for the independent variable coefficient.

- n:

  The sample size (number of complete cases).

- equation:

  The regression equation string.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## See also

[`PlotAssociations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAssociations.md),
[`PlotSigAssociations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSigAssociations.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

result <- PlotPartialRegressionScatter(
  df_All,
  IndepVar = "age",
  DepVar = "AXL",
  covariates = "Adiponectin"
)

result$plot
#> `geom_smooth()` using formula = 'y ~ x'
```
