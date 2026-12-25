# Plot a diagnostic likelihood-ratio heatmap

Visualizes results created by
[`DiagnosticLR_CreateTable()`](https://rdastgh1.github.io/SciDataReportR/reference/DiagnosticLR_CreateTable.md)
without recomputing statistics. Tile fill is log2(LR), so reciprocal
evidence is equally distant from LR 1. Multi-outcome input can return a
compact screening overview alongside outcome-specific diagnostic panels.

## Usage

``` r
DiagnosticLR_PlotHeatmap(
  x,
  result = c("all", "positive", "negative"),
  predictor_order = c("original", "alphabetical", "strength", "cluster"),
  outcome_order = c("original", "alphabetical", "strength", "cluster"),
  orientation = c("auto", "predictors_rows", "outcomes_rows"),
  show_values = "auto",
  show_ci_marker = TRUE,
  facet_strata = TRUE,
  cap = NULL,
  na_color = "grey90",
  multi_outcome = c("auto", "combined", "split")
)
```

## Arguments

- x:

  An object returned by
  [`DiagnosticLR_CreateTable()`](https://rdastgh1.github.io/SciDataReportR/reference/DiagnosticLR_CreateTable.md),
  or a tidy data frame compatible with its `Results` element.

- result:

  Diagnostic result levels to display: `"all"`, `"positive"`, or
  `"negative"`. Positive and negative selections require the result
  object.

- predictor_order:

  Predictor ordering: `"original"`, `"alphabetical"`, `"strength"`, or
  `"cluster"`.

- outcome_order:

  Outcome ordering with the same choices.

- orientation:

  Tile orientation: `"auto"`, `"predictors_rows"`, or `"outcomes_rows"`.

- show_values:

  `"auto"`, `TRUE`, or `FALSE`; auto labels at most 150 tiles.

- show_ci_marker:

  Logical; append `*` when the unadjusted LR CI excludes 1.

- facet_strata:

  Logical; facet separate diagnostic strata when present.

- cap:

  Optional positive maximum absolute log2(LR) for color scaling.

- na_color:

  Fill color for unavailable LR values.

- multi_outcome:

  Multi-outcome display: `"auto"` returns a split overview/panel list
  for multiple outcomes, `"combined"` returns one all-results matrix,
  and `"split"` always returns the linked plot list.

## Value

A named list. Single-outcome and combined displays contain
`DiagnosticLR`, `DiagnosticMatrices`, `DiagnosticLRData`, and
`DiagnosticMatrixData`. Split multi-outcome displays contain `Overview`,
`ByOutcome`, `DiagnosticMatrices`, and their corresponding tidy data.

## Reading the plot

- **Rows** show predictor results with
  `orientation = "predictors_rows"`.

- **Columns** show outcomes in that orientation.

- **Color** shows the log2 likelihood ratio. A likelihood ratio of 1 is
  neutral.

- **Shape and size** are fixed for the tiles. An asterisk indicates that
  the unadjusted confidence interval excludes 1.

- **Missing cells**. Check the underlying counts for unavailable
  estimates. In the diagnostic matrices, the columns show outcome status
  and color shows probability.

## See also

[`DiagnosticLR_CreateTable()`](https://rdastgh1.github.io/SciDataReportR/reference/DiagnosticLR_CreateTable.md)
to calculate displayed LRs.

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_Labelled <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
lr <- DiagnosticLR_CreateTable(df_Labelled, "Diagnosis",
  c("sex", "Genotype"), positive_level = "Impaired")
#> Diagnosis: 'Impaired' treated as outcome-positive.
plots <- DiagnosticLR_PlotHeatmap(lr)
plots$DiagnosticLR

plots$DiagnosticMatrices
```
