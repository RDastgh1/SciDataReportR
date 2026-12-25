# Plot correlations heatmap

Computes correlations or partial correlations and plots a heatmap.
Handles:

- continuous + categorical covariates

- labelled data

- non-syntactic names

- sparse real-world datasets

- ordinal variables

- partial correlations via residualization

## Usage

``` r
PlotCorrelationsHeatmap(
  data,
  predictor_vars = NULL,
  outcome_vars = NULL,
  covariates = NULL,
  method = "pearson",
  Relabel = TRUE,
  Ordinal = NULL,
  TreatOrdinalAs = "Categorical",
  min_n = 3,
  eps = 1e-12,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  triangle = c("full", "upper", "lower"),
  IncludeTrendSymbol = FALSE,
  Data = lifecycle::deprecated(),
  xVars = lifecycle::deprecated(),
  yVars = lifecycle::deprecated(),
  covars = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue"
)
```

## Arguments

- data:

  data.frame

- predictor_vars:

  character vector

- outcome_vars:

  character vector

- covariates:

  Optional numeric or categorical covariates. Pearson partial
  correlations use pair-specific complete cases and residual degrees of
  freedom `n - rank(design) - 1` (design includes the intercept).

- method:

  Pearson, Spearman or Kendall. Adjusted Spearman uses average ranks for
  both variables and numeric covariates before residualization, with
  approximate t inference using residual degrees of freedom. Adjusted
  Kendall is unavailable. Pearson intervals use the Fisher
  transformation. Failed adjustments are excluded from testing and
  correction.

- Relabel:

  use labels

- Ordinal:

  TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered
  factors.

- TreatOrdinalAs:

  How ordinal variables are handled. `"Continuous"` includes ordinal
  scores and `"Exclude"` omits them.

- min_n:

  minimum complete rows

- eps:

  Minimum residual variance after standardizing both variables.

- fdr_scope:

  BH across distinct testable pairs (`"matrix"`), within each column
  (`"per_outcome"`) or within each row (`"per_predictor"`). Variables
  are never tested against themselves.

- cluster_rows, cluster_columns:

  Logical; cluster predictor rows and/or outcome columns from their
  displayed correlation profiles. Defaults retain the caller-supplied
  variable order.

- triangle:

  Display `"full"` (default), `"upper"`, or `"lower"` half of a
  symmetric correlation matrix. This affects the plot only; returned
  matrices remain complete. Triangle display is applied only when the
  same variables occur on both axes.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- xVars:

  **Deprecated** (since 19.15.0). Use `predictor_vars` instead.

- yVars:

  **Deprecated** (since 19.15.0). Use `outcome_vars` instead.

- covars:

  **Deprecated** (since 19.15.0). Use `covariates` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

## Value

Use `$Unadjusted$plot` and `$FDRCorrected$plot` to view the heatmaps.
Each branch contains `r`, `p` and `npairs` matrices. Check `npairs` for
the number of observations contributing to each cell and `$Diagnostics`
for unavailable comparisons. `$Results` and `$Metadata` contain the
long-form results and settings. `$p` and `$p_fdr` alias the two
branches.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## Reading the plot

- **Rows** show predictors.

- **Columns** show outcomes.

- **Color** shows the signed correlation.

- **Shape and size** are fixed for the tiles. Stars indicate
  significance.

- **Missing cells**. A correlation cannot be estimated if a variable is
  constant or too few paired observations remain. Check whether the
  display hides one triangle of a symmetric matrix.

## See also

[See full
example](https://rdastgh1.github.io/SciDataReportR/articles/PlotCorrelationsHeatmap.html)

[`PlotBlandAltman()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotBlandAltman.md),
[`PlotAssociations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAssociations.md),
[`PlotCorrelationComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationComparisons.md),
[`PlotSplitCorrelationHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSplitCorrelationHeatmap.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)

# Attach labels for readable axes
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

# Square heatmap: the same 10 variables on both axes
vars_Biomarkers <- c("age", "AXL", "Adiponectin", "Alpha_1_Antitrypsin",
          "Alpha_2_Macroglobulin", "Apolipoprotein_A1", "Apolipoprotein_B",
          "C_Reactive_Protein", "Cortisol", "Insulin")

square <- PlotCorrelationsHeatmap(
  df_All,
  predictor_vars = vars_Biomarkers,
  outcome_vars = vars_Biomarkers
)
square$Unadjusted$plot

square$FDRCorrected$plot


# Show each symmetric pair once; estimates and p-value matrices stay full.
upper <- PlotCorrelationsHeatmap(
  df_All,
  predictor_vars = vars_Biomarkers,
  outcome_vars = vars_Biomarkers,
  triangle = "upper"
)
upper$FDRCorrected$plot


# Rectangular heatmap: different variables on x and y
rectangular <- PlotCorrelationsHeatmap(
  df_All,
  predictor_vars = c("age", "AXL", "Adiponectin", "Cortisol", "Insulin"),
  outcome_vars = c("Apolipoprotein_A1", "Apolipoprotein_B",
                   "C_Reactive_Protein", "Ferritin", "Leptin")
)
rectangular$Unadjusted$plot
```
