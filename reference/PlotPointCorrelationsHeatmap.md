# Plot Point-Biserial Correlations Between Binary and Continuous Variables

Calculates point-biserial correlations (binary vs continuous) with
explicit 0/1 coding where 1 == PositiveLevel from
[`CreateBinaryMapping()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateBinaryMapping.md),
and renders heatmap-style tiles.

## Usage

``` r
PlotPointCorrelationsHeatmap(
  data,
  CatVars,
  ContVars,
  covariates = NULL,
  Relabel = TRUE,
  Ordinal = NULL,
  binary_map = NULL,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  IncludeTrendSymbol = FALSE,
  Data = lifecycle::deprecated(),
  Covariates = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "ByRole"
)
```

## Arguments

- data:

  A data frame.

- CatVars:

  Character vector of binary categorical variables.

- ContVars:

  Character vector of continuous variables.

- covariates:

  Optional numeric or categorical covariates. After binary-map coding,
  partial Pearson correlations use the same pairwise engine as
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md).
  Tests use residual degrees of freedom `n - rank(design) - 1`,
  including the intercept in the design rank. Complete cases are
  selected separately for each pair and its covariates. Failed
  adjustments and pairs with fewer than three observations are
  unavailable.

- Relabel:

  Logical; use sjlabelled variable labels for axes.

- Ordinal:

  Set to TRUE to include ordered factors or FALSE to exclude them.

- binary_map:

  Optional mapping as returned by
  [`CreateBinaryMapping()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateBinaryMapping.md).
  If NULL, a mapping is created internally for `CatVars`.

- fdr_scope:

  Use `"matrix"` to adjust across all pairs, `"per_outcome"` across
  binary variables within each continuous outcome, or `"per_predictor"`
  across continuous outcomes within each binary variable.

- cluster_rows, cluster_columns:

  Logical; cluster continuous y-axis rows and/or binary x-axis columns
  using displayed correlation profiles.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- Data:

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

- TreatOrdinalAs:

  Keep binary groups in `CatVars` and use ordered level ranks in
  `ContVars`. Options are `"ByRole"`, `"Exclude"`. Supply only one
  ordinal option.

## Value

Check `$BinaryMapping` before interpreting the sign. With no covariates,
a positive point-biserial correlation means the group coded 1 has a
higher mean. Use `$Unadjusted$plot` or `$FDRCorrected$plot` for the
heatmap. Review `$Results`, `$Diagnostics` and `$Metadata` for
individual tests.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## Reading the plot

- **Rows** show continuous measurements.

- **Columns** show binary variables.

- **Color** shows the point-biserial correlation. Check which binary
  level was coded as 1.

- **Shape and size** are fixed for the tiles. Stars indicate
  significance.

- **Missing cells**. A correlation cannot be estimated if a variable is
  constant or too few paired observations remain. Check whether the
  display hides one triangle of a symmetric matrix.

## See also

[`PlotDirectionalHeatmaps()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotDirectionalHeatmaps.md),
[`PlotPhiHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPhiHeatmap.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

fit <- PlotPointCorrelationsHeatmap(
  data = df_All, CatVars = c("Diagnosis", "sex"),
  ContVars = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7"), fdr_scope = "per_predictor"
)
fit$BinaryMapping
#>    Variable     Label PositiveLevel NegativeLevel
#> 1 Diagnosis Diagnosis      Impaired       Control
#> 2       sex       Sex          Male        Female
fit$FDRCorrected$plot
```
