# Compare correlations between two independent groups

Compare the same correlation in two independent groups. `DeltaR` is the
comparison group correlation minus the reference group correlation. A
positive value means the correlation is more positive in the comparison
group. Check `TestAvailable` and `ComparisonStatus` before reporting a
p-value. Stripes mark a change of sign.

## Usage

``` r
PlotCorrelationComparisons(
  data,
  predictor_vars = NULL,
  outcome_vars = NULL,
  group_var,
  comparison_group = NULL,
  reference_group = NULL,
  covariates = NULL,
  method = "pearson",
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  min_n = 4,
  eps = 1e-12,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  reversal_style = c("outline", "stripe", "none"),
  interactive = c("none", "plotly", "girafe", "both"),
  low_color = "#B2182B",
  mid_color = "white",
  high_color = "#2166AC",
  color_limits = c(-2, 2),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  triangle = c("full", "upper", "lower"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

## Arguments

- data:

  A data frame.

- predictor_vars:

  Character vector of predictor variables. If `NULL`, variable selection
  is inherited from
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md).

- outcome_vars:

  Optional character vector of outcome variables. If `NULL`, the same
  variables are used on both axes.

- group_var:

  Character string naming the grouping variable.

- comparison_group:

  Optional level of `group_var` used as the comparison group. Positive
  DeltaR values indicate a more positive correlation in this group
  relative to the reference group.

- reference_group:

  Optional level of `group_var` used as the reference group.

- covariates:

  Optional character vector of covariates used to calculate partial
  correlations within each group.

- method:

  Correlation method. Either `"pearson"` or `"spearman"`.

- Relabel:

  Logical indicating whether variable labels should be used when
  available.

- TreatOrdinalAs:

  Passed to
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md).

- min_n:

  Minimum number of complete observations required for an individual
  correlation.

- eps:

  Variance tolerance passed to
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md).

- fdr_scope:

  Scope for FDR correction of correlation-comparison tests. One of
  `"matrix"`, `"per_outcome"`, or `"per_predictor"`.

- reversal_style:

  How correlations with opposite signs should be shown. One of
  `"outline"` (default), `"stripe"`, or `"none"`. Stripes are a
  static-only display option and require `ggpattern`.

- interactive:

  Optional interactive output. One of `"none"` (default), `"plotly"`,
  `"girafe"`, or `"both"`. Static ggplots are always retained in
  `Unadjusted$plot` and `FDRCorrected$plot`; requested widgets are added
  under `Interactive`.

- low_color:

  Color representing negative DeltaR values.

- mid_color:

  Color representing DeltaR = 0.

- high_color:

  Color representing positive DeltaR values.

- color_limits:

  Limits for the DeltaR color scale. The theoretical range is -2 to 2.

- cluster_rows, cluster_columns:

  Logical; cluster heatmap rows and columns.

- triangle:

  Display "full" (default), "upper", or "lower" half of a symmetric
  comparison matrix. This affects plots only; returned matrices and
  Results remain complete.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

## Value

A list containing:

- Correlations:

  The original
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md)
  objects for the comparison and reference groups.

- Unadjusted:

  Matrices and heatmap using raw comparison p-values.

- FDRCorrected:

  Matrices and heatmap using FDR-adjusted comparison p-values.

- Results:

  A tibble with one row per correlation pair.

- DirectionReversal:

  Logical matrix indicating opposite correlation signs between groups.

- Metadata:

  Comparison settings, group information, and the inferential
  approximation used.

- Interactive:

  Optional Plotly and/or ggiraph widgets.

## Details

Pearson correlations without covariates use the usual
independent-samples Fisher-z comparison. Spearman and residualized
partial-correlation comparisons use an approximate Fisher-z calculation;
inspect `Results$InferenceStatus` or `Metadata$InferenceStatus` before
interpreting those p-values. Perfect correlations retain the descriptive
difference but the Fisher test is unavailable. Inspect `Diagnostics` for
failures.

When `comparison_group` and `reference_group` are both omitted for a
two-level factor, the first factor level is used as the reference group
and the second factor level as the comparison group. For non-factor
grouping variables, observed order is used. When more than two groups
are present, both groups must be specified explicitly.

Categorical input safeguards apply to `group_var`. Numeric columns are
converted locally to factors, with a warning, only when all observed
values are finite whole-number codes and there are at most 10 distinct
non-missing values. Other numeric inputs error: explicitly convert the
column to a factor first if categorical treatment is intended (for
example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values
alone do not establish categorical meaning. Factors, character columns,
and logical columns are accepted; more than 10 observed categories warn
and continue. Entirely missing columns produce unavailable statistical
requests; unsupported types error. Caller data are unchanged, and
existing restrictions on the required number of groups still apply.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## Reading the plot

- **Rows** show predictors.

- **Columns** show outcomes.

- **Color** shows the comparison group correlation minus the reference
  group correlation.

- **Shape and size** are fixed for the tiles. Symbols refer to the
  difference between correlations.

- **Missing cells**. Check `ComparisonStatus` when either group has too
  few observations or a constant variable.

## References

Patterned tiles use `ggpattern`. Interactive plots use `ggiraph` or
`plotly`.

Mike FC, Davis T, ggplot2 authors (2026). ggpattern: 'ggplot2' Pattern
Geoms. R package version 1.3.1.
[doi:10.32614/CRAN.package.ggpattern](https://doi.org/10.32614/CRAN.package.ggpattern)

Gohel D, Skintzos P (2026). ggiraph: Make 'ggplot2' Graphics
Interactive. R package version 0.9.6.
[doi:10.32614/CRAN.package.ggiraph](https://doi.org/10.32614/CRAN.package.ggiraph)

Sievert C (2020). Interactive Web-Based Data Visualization with R,
plotly, and shiny. Chapman and Hall/CRC. ISBN 9781138331457.
[doi:10.1201/9780429447273](https://doi.org/10.1201/9780429447273)

## See also

[`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md),
[`PlotSplitCorrelationHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSplitCorrelationHeatmap.md),
[`PlotSigCorrelations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSigCorrelations.md)

## Examples

``` r
library(dplyr)
#> 
#> Attaching package: ‘dplyr’
#> The following objects are masked from ‘package:stats’:
#> 
#>     filter, lag
#> The following objects are masked from ‘package:base’:
#> 
#>     intersect, setdiff, setequal, union

data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

vars_Biomarkers <- c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                     "Adiponectin", "Leptin", "Fibrinogen", "MMP7")
fit <- PlotCorrelationComparisons(
  data = df_All, predictor_vars = vars_Biomarkers,
  outcome_vars = vars_Biomarkers, group_var = "Diagnosis",
  triangle = "upper",
  reference_group = "Control", comparison_group = "Impaired"
)
#> Comparing Impaired to Control: DeltaR = r(Impaired) - r(Control).
fit$FDRCorrected$plot

fit$Results %>%
  dplyr::select(Predictor, Outcome, DeltaR, PValue, TestAvailable, ComparisonStatus) %>%
  head()
#> # A tibble: 6 × 6
#>   Predictor Outcome      DeltaR PValue TestAvailable ComparisonStatus
#>   <chr>     <chr>         <dbl>  <dbl> <lgl>         <chr>           
#> 1 Ferritin  Calbindin    0.0663  0.498 TRUE          Testable        
#> 2 Ferritin  Cortisol    -0.153   0.218 TRUE          Testable        
#> 3 Ferritin  Insulin     -0.0457  0.678 TRUE          Testable        
#> 4 Ferritin  Adiponectin -0.130   0.293 TRUE          Testable        
#> 5 Ferritin  Leptin      -0.132   0.275 TRUE          Testable        
#> 6 Ferritin  Fibrinogen   0.0855  0.474 TRUE          Testable        

data(SampleData)

# If sex is a factor with levels c("Male", "Female"),
# Male is automatically the reference and Female the comparison.
#
# res <- PlotCorrelationComparisons(
#   data = df_All,
#   predictor_vars = c("age", "AXL", "Ferritin", "IL_6"),
#   outcome_vars = c("Cortisol", "Insulin"),
#   group_var = "sex",
#   covariates = "Diagnosis",
#   method = "spearman",
#   triangle = "full"
# )
#
# res$FDRCorrected$plot
```
