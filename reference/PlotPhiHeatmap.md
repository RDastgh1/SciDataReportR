# Plot Phi Correlations Between Binary Variables

Computes pairwise phi coefficients between binary categorical variables
with explicit 0/1 coding (1 == PositiveLevel from
[`CreateBinaryMapping()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateBinaryMapping.md)),
then renders heatmap-style plots with raw and FDR-adjusted significance.

## Usage

``` r
PlotPhiHeatmap(
  data,
  CatVars,
  Relabel = TRUE,
  binary_map = NULL,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  triangle = c("full", "upper", "lower"),
  IncludeTrendSymbol = FALSE,
  Data = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue",
  covariates = NULL
)
```

## Arguments

- data:

  A data frame.

- CatVars:

  Character vector of binary categorical variable names.

- Relabel:

  Logical; if TRUE, uses sjlabelled variable labels for axes.

- binary_map:

  Optional mapping as returned by
  [`CreateBinaryMapping()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateBinaryMapping.md).
  If NULL, a mapping is created internally for `CatVars`.

- fdr_scope:

  Use `"matrix"` to adjust across the matrix, `"per_outcome"` for a
  separate family within each y-axis variable, or `"per_predictor"` for
  a separate family within each x-axis variable. `triangle` controls
  which cells are drawn.

- cluster_rows, cluster_columns:

  Logical; cluster y-axis rows and/or x-axis columns using displayed
  Phi-coefficient profiles.

- triangle:

  Display `"full"` (default), `"upper"`, or `"lower"` half of the
  symmetric Phi matrix. This affects the plot only; returned results
  remain complete.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

- covariates:

  Optional character vector naming numeric or categorical adjustment
  variables. Covariates are excluded from the heatmap axes; explicitly
  requesting them on an axis produces a warning. Binary variables retain
  their positive-level 0/1 coding. Adjusted estimates are partial
  Pearson correlations, using pair-specific complete cases and residual
  test degrees of freedom `n - rank(design) - 1` (including the
  intercept). Failed adjustments warn and are marked failed in `Results`
  and `Metadata`; fallback estimates do not carry adjusted significance.
  `Unadjusted` refers to raw p-values, including when estimates adjust
  for covariates. Without covariates, existing estimates and tests are
  unchanged.

## Value

A list with:

- `Unadjusted`: list(PvalTable, plot)

- `FDRCorrected`: list(PvalTable, plot)

- `method`: "Phi", or "Partial correlation" with covariates

- `Covariates`: adjustment variable names

- The legacy `Phi` column also holds partial correlations when adjusted

- `Relabel`

- `BinaryMapping` (used)

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## Reading the plot

- **Rows** show binary outcomes.

- **Columns** show binary predictors.

- **Color** shows the phi coefficient. Reversing the coding of one
  variable changes the sign.

- **Shape and size** are fixed for the tiles. Stars indicate
  significance.

- **Missing cells**. A correlation cannot be estimated if a variable is
  constant or too few paired observations remain. Check whether the
  display hides one triangle of a symmetric matrix.

## See also

[`PlotDirectionalHeatmaps()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotDirectionalHeatmaps.md),
[`PlotPointCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPointCorrelationsHeatmap.md)

## Examples

``` r
# Simulate symptoms recorded at a single visit
set.seed(42)
severity <- rnorm(180)
df_Symptoms <- data.frame(
  Fatigue = severity + rnorm(180) > 0,
  Dizziness = severity + rnorm(180) > 0.4,
  Headache = rnorm(180) > 0.5,
  Palpitations = severity + rnorm(180) > 0.8,
  Nausea = rnorm(180) > 1,
  Breathlessness = severity + rnorm(180) > 0.7
)
df_Symptoms[] <- lapply(df_Symptoms, factor, levels = c(FALSE, TRUE),
                        labels = c("Absent", "Present"))
fit <- PlotPhiHeatmap(df_Symptoms, CatVars = names(df_Symptoms), triangle = "upper")
fit$BinaryMapping
#>         Variable          Label PositiveLevel NegativeLevel
#> 1        Fatigue        Fatigue       Present        Absent
#> 2      Dizziness      Dizziness       Present        Absent
#> 3       Headache       Headache       Present        Absent
#> 4   Palpitations   Palpitations       Present        Absent
#> 5         Nausea         Nausea       Present        Absent
#> 6 Breathlessness Breathlessness       Present        Absent
fit$FDRCorrected$plot
```
