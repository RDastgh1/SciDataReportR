# Create directional heatmaps across continuous & binary variables

Combines:

- Continuous~Continuous (Pearson/Spearman)

- Binary~Binary (Phi; 1 == PositiveLevel)

- Binary~Continuous (r_pb; 1 == PositiveLevel) into a square or
  rectangular heatmap with raw and FDR-star overlays.

## Usage

``` r
PlotDirectionalHeatmaps(
  data,
  variables = NULL,
  Relabel = TRUE,
  Ordinal = NULL,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  triangle = c("full", "upper", "lower"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  predictor_vars = NULL,
  outcome_vars = NULL,
  Data = lifecycle::deprecated(),
  xVars = lifecycle::deprecated(),
  yVars = lifecycle::deprecated(),
  covariates = NULL,
  TreatOrdinalAs = "Continuous"
)
```

## Arguments

- data:

  A data frame.

- variables:

  Character vector of variables to include (subset of `data` columns).
  The analysis is symmetric: every variable is related to every other,
  so a single variable set defines both axes. If NULL, uses all detected
  continuous + binary vars.

- Relabel:

  Logical; use sjlabelled variable labels if present.

- Ordinal:

  Set to TRUE to include ordered factors or FALSE to exclude them.

- fdr_scope:

  One of `"matrix"` (default), `"per_outcome"`, or `"per_predictor"`,
  threaded through to the three sub-analyses
  ([`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md),
  [`PlotPhiHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPhiHeatmap.md),
  [`PlotPointCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPointCorrelationsHeatmap.md)).
  Correction is applied within each sub-analysis block
  (continuous~continuous, binary~binary, binary~continuous), matching
  historical behavior; each sub-function's documented outcome
  orientation applies within its block. In two-set mode only requested
  pairs enter these families; point-biserial outcomes remain the
  continuous variables regardless of display axis.

- cluster_rows, cluster_columns:

  Logical; cluster heatmap rows and columns.

- triangle:

  Ignored in two-set mode. Display `"full"` (default), `"upper"`, or
  `"lower"` half of a symmetric directional matrix. This affects plots
  only and is applied only when the same variables occur on both axes.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

- predictor_vars, outcome_vars:

  Optional column (x-axis) and row (y-axis) variable sets, respectively,
  matching historical `xVars` and `yVars`. Supply both for rectangular
  mode; `variables` (with a warning) and `triangle` are ignored.
  Self-pairs are blank. A single set uses both axes. Legacy positional
  character vectors in arguments two and three mean columns and rows; a
  logical third argument still means `Relabel`.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- xVars:

  **Deprecated** (since 19.15.0). Use `predictor_vars` instead.

- yVars:

  **Deprecated** (since 19.15.0). Use `outcome_vars` instead.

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

- TreatOrdinalAs:

  By default, keep binary groups and score other ordered variables by
  rank. Explicit `"Continuous"` also ranks binary groups.
  `"Categorical"` requires two levels. Options are `"Continuous"`,
  `"Categorical"`, `"Exclude"`. Supply only one ordinal option.

## Value

list(Unadjusted, FDRCorrected, Relabel, BinaryMapping, Excluded)

## Details

Constant variables (no variation in the current data) are automatically
excluded before computing any tiles.

## Note

The analysis covers continuous and binary variables. Multi-level
categorical variables (more than two levels) are not placed on the
heatmap.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## Reading the plot

- **Rows** show the variables on the y-axis (`outcome_vars`).

- **Columns** show the variables on the x-axis (`predictor_vars`).

- **Color** shows the signed association. The type of coefficient
  depends on the two variable types.

- **Shape and size** are fixed for the tiles. Stars indicate
  significance.

- **Missing cells**. A correlation cannot be estimated if a variable is
  constant or too few paired observations remain. Check whether the
  display hides one triangle of a symmetric matrix.

## See also

[`PlotPhiHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPhiHeatmap.md),
[`PlotPointCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPointCorrelationsHeatmap.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)

# Attach labels and factor levels so binary variables are detected and
# axis labels are readable
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

# A mix of binary categorical (Diagnosis, sex) and continuous variables
result <- PlotDirectionalHeatmaps(
  df_All,
  variables = c("Diagnosis", "sex", "age", "AXL", "Adiponectin",
                "Alpha_1_Antitrypsin", "C_Reactive_Protein", "Cortisol",
                "Insulin", "Leptin")
)

# Raw p-value directional heatmap
result$Unadjusted$plot


# FDR-adjusted directional heatmap
result$FDRCorrected$plot


# Show each symmetric variable pair once.
upper <- PlotDirectionalHeatmaps(
  df_All,
  variables = c("Diagnosis", "sex", "age", "AXL", "Adiponectin",
                "Alpha_1_Antitrypsin", "C_Reactive_Protein", "Cortisol",
                "Insulin", "Leptin"),
  triangle = "upper"
)
upper$FDRCorrected$plot


# Different column and row sets (historical xVars/yVars orientation).
rectangular <- PlotDirectionalHeatmaps(
  df_All, predictor_vars = c("Diagnosis", "age"),
  outcome_vars = c("sex", "AXL", "Leptin")
)
rectangular$Unadjusted$plot


# Adjust every correlation block for age and sex.
adjusted <- PlotDirectionalHeatmaps(
  df_All, variables = c("Diagnosis", "AXL", "Leptin"),
  covariates = c("age", "sex")
)
adjusted$FDRCorrected$plot


# How binary variables were coded (which level counts as the positive one)
result$BinaryMapping
#>    Variable     Label PositiveLevel NegativeLevel
#> 1 Diagnosis Diagnosis      Impaired       Control
#> 2       sex       Sex          Male        Female
```
