# Screen associations between continuous and categorical variables

Screen a mix of continuous and categorical variables in one matrix. The
x-axis contains outcomes and the y-axis contains predictors. Color shows
absolute effect size. Shape shows significance for the selected p-value.

## Usage

``` r
PlotMiningMatrix(
  data,
  outcome_vars,
  predictor_vars = NULL,
  covariates = NULL,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  Parametric = TRUE,
  Data = lifecycle::deprecated(),
  OutcomeVars = lifecycle::deprecated(),
  PredictorVars = lifecycle::deprecated(),
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  IncludeTrendSymbol = FALSE,
  Covariates = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue"
)
```

## Arguments

- data:

  A data frame.

- outcome_vars:

  Variable names for the columns of the matrix.

- predictor_vars:

  Variable names for the rows. If omitted, the same variables appear on
  both axes.

- covariates:

  Variable names to exclude from the tested axes. Listing a covariate
  here does not adjust the individual models for that variable.

- Relabel:

  Use labels instead of names.

- TreatOrdinalAs:

  How ordinal variables are handled: `"Categorical"`, `"Continuous"`,
  `"Both"`, or `"Exclude"`. With `"Both"`, each ordered variable is
  tested as categories and as ranks against other variables. The two
  versions of the same variable are never compared with each other.

- Parametric:

  Use parametric tests.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- OutcomeVars:

  **Deprecated** (since 19.15.0). Use `outcome_vars` instead.

- PredictorVars:

  **Deprecated** (since 19.15.0). Use `predictor_vars` instead.

- fdr_scope:

  One of `"matrix"`, `"per_outcome"`, or `"per_predictor"`. Correction
  includes only requested pairs. Matrix scope counts each unordered pair
  once. `"per_outcome"` groups by x-axis outcome (`XVar`), correcting
  over predictors; `"per_predictor"` groups by y-axis predictor
  (`YVar`), correcting over outcomes.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`. Defaults to FALSE;
  the trend legend entry is omitted when disabled.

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

`screen$Unadjusted$plot` contains the plot, including when
`PVar = "PValueFDR"`. Inspect `screen$Unadjusted$PvalTable` for raw and
BH values and `screen$Unadjusted$Missing` for requested pairs without
finite p-values. `screen$Results` and `screen$Metadata` contain the
numerical results and settings.

## Details

Numeric pairs use Pearson correlation when `Parametric = TRUE`, and
Spearman otherwise. Categorical/numeric pairs use ANOVA or
Kruskal-Wallis in either orientation; categorical pairs use chi-squared
tests. Logical columns are converted locally to FALSE/TRUE factors,
preserving labels. Missing effect sizes retain their p-values and plot
in neutral grey. Colors represent absolute effect sizes on a fixed 0–1
scale with a square-root transformation to emphasize smaller effects.
Values outside these limits are squished to the endpoints for color
mapping only; legend labels and returned estimates remain in original
effect-size units. Significance requires the selected p-value to be
below `Pthresh`. At the default cutoff, circles represent p \>= 0.05,
triangles for 0.01 \< p \< 0.05, squares for 0.001 \< p \<= 0.01, and
diamonds for p \<= 0.001. With `IncludeTrendSymbol = TRUE`, plus signs
represent 0.05 \< p \<= 0.10 and circles represent p = 0.05 or p \>
0.10. Marker sizes are fixed across plots: circle 2, plus 2.7, triangle
3.5, square 4, and diamond 6. The legend includes all enabled bands at
these sizes. `Unadjusted$Missing` lists requested non-self pairs without
a finite p-value.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## Reading the plot

- **Rows** show predictors.

- **Columns** show outcomes.

- **Color** shows the absolute effect size. Use
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md)
  to check whether a correlation is positive or negative.

- **Shape and size** indicate the significance category for the selected
  p-value. The example uses Benjamini-Hochberg correction across 24
  tests.

- **Missing cells**. Check `Unadjusted$Missing` for untested pairs. Grey
  points have no effect size.

## References

For unadjusted group comparisons,
[`PlotAnovaRelationshipsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnovaRelationshipsMatrix.md)
uses `rstatix`.

Kassambara A (2026). rstatix: Pipe-Friendly Framework for Basic
Statistical Tests. R package version 1.1.0.
[doi:10.32614/CRAN.package.rstatix](https://doi.org/10.32614/CRAN.package.rstatix)

## See also

[See full
example](https://rdastgh1.github.io/SciDataReportR/articles/PlotMiningMatrix.html)

See
[`vignette("PlotMiningMatrix", package = "SciDataReportR")`](https://rdastgh1.github.io/SciDataReportR/articles/PlotMiningMatrix.md)
for a larger panel and a comparison of raw and adjusted p-values.
[`PlotAnovaRelationshipsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnovaRelationshipsMatrix.md),
[`PlotChiSqCovar()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotChiSqCovar.md),
[`PlotPairwiseMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPairwiseMiningMatrix.md),
[`MakePairwiseHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/MakePairwiseHeatmap.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

vars_Biomarkers <- c("Ab_42", "Calbindin", "Cortisol", "Insulin",
                     "Adiponectin", "Leptin", "Fibrinogen", "MMP7")
vars_Clinical <- c("age", "sex", "Diagnosis")
screen <- PlotMiningMatrix(
  data = df_All,
  predictor_vars = vars_Biomarkers,
  outcome_vars = vars_Clinical,
  fdr_scope = "matrix",
  PVar = "PValueFDR"
)
screen$Unadjusted$plot


# Does amyloid beta 42 vary with age, sex or diagnosis?
df_Results <- screen$Results
df_Results[df_Results$Predictor == "Ab_42",
           c("OutcomeLabel", "Test", "N", "Estimate", "PValue", "PValueFDR")]
#> # A tibble: 3 × 6
#>   OutcomeLabel Test            N   Estimate   PValue PValueFDR
#>   <chr>        <chr>       <dbl>      <dbl>    <dbl>     <dbl>
#> 1 Diagnosis    ANOVA         233 0.2        7.13e-13  8.55e-12
#> 2 Age          Correlation   226 0.0145     8.28e- 1  9.46e- 1
#> 3 Sex          ANOVA         233 0.00000853 9.65e- 1  9.85e- 1
```
