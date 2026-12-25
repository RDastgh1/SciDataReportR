# Plot correlations within two strata as split triangles

Display within-group correlations for two groups in opposite halves of
one matrix. BH correction is applied separately within each group. To
test whether the correlations differ between independent groups, use
[`PlotCorrelationComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationComparisons.md).

## Usage

``` r
PlotSplitCorrelationHeatmap(
  data,
  predictor_vars = NULL,
  outcome_vars = NULL,
  split_var,
  split_levels = NULL,
  covariates = NULL,
  method = "pearson",
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  min_n = 3,
  eps = 1e-12,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  IncludeTrendSymbol = FALSE,
  interactive = c("none", "plotly"),
  Pthresh = 0.05,
  PVar = "PValue"
)
```

## Arguments

- data:

  A long data frame with one column per measured variable and a column
  identifying the stratum of each record.

- predictor_vars, outcome_vars:

  Character vectors passed to
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md).
  Predictors are rows and outcomes are columns. Defaults use numeric
  predictors (excluding `split_var`) and the same variables as outcomes.

- split_var:

  Name of the column identifying strata.

- split_levels:

  Two observed values of `split_var`, in triangle order. If omitted,
  exactly two observed values are required; factor order is respected,
  otherwise first-observed order is used.

- covariates, method, Relabel, TreatOrdinalAs, min_n, eps, fdr_scope,
  IncludeTrendSymbol:

  Passed to
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md).
  FDR correction is performed separately within each stratum, before any
  display alignment.

- interactive:

  Either `"none"` (default) or `"plotly"`. Static plots are always
  returned; Plotly widgets require the suggested plotly package.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

## Value

A list with `Unadjusted` and `FDRCorrected`, each containing a static
`plot` and named lists of matrices `r`, `p`, and `npairs`, indexed by
split level. `p` and `p_fdr` alias these branches. `Correlations` holds
the source results; `Results` contains one row per stratum and cell;
`Metadata` records settings, axis order, counts, and unavailable
results. Optional widgets are in `Interactive$Plotly$Unadjusted` and
`Interactive$Plotly$FDRCorrected`.

## Details

Stars test the correlation within each stratum, not the difference
between strata. No between-stratum test is performed. Missing split
values are excluded with a warning. Unavailable correlations remain
visible as gray triangles, with counts and status in `Results`.
`Unadjusted` refers to raw p-values; requested covariate adjustment is
retained in both output branches.

Labels are inherited from the source correlation results (normally
attached from a codebook using
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)).
Variable identifiers, rather than labels, determine cell identity, so
duplicate display labels are supported.

Categorical input safeguards apply to `split_var`. Numeric columns are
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

- **Color** shows the correlation within each stratum. Match each part
  of the tile to the legend.

- **Shape and size** are fixed for the tiles. Stars apply to each
  stratum separately. Use
  [`PlotCorrelationComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationComparisons.md)
  to test the difference.

- **Missing cells**. A missing portion indicates an unavailable
  correlation in that stratum.

## References

Interactive plots use
[`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html).

Sievert C (2020). Interactive Web-Based Data Visualization with R,
plotly, and shiny. Chapman and Hall/CRC. ISBN 9781138331457.
[doi:10.1201/9780429447273](https://doi.org/10.1201/9780429447273)

## See also

[`PlotCorrelationComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationComparisons.md),
[`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md),
[`PlotSigCorrelations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSigCorrelations.md)

## Author

Aparna Bhattacharyya (original split-triangle wrapper).

## Examples

``` r
library(dplyr)

data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

vars_Biomarkers <- c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7")
fit <- PlotSplitCorrelationHeatmap(
  data = df_All, predictor_vars = vars_Biomarkers,
  split_var = "sex", split_levels = c("Female", "Male")
)
fit$FDRCorrected$plot

fit$Results %>% dplyr::select(Group, Outcome, Predictor, PValueFDR) %>% head()
#> # A tibble: 6 × 4
#>   Group  Outcome  Predictor   PValueFDR
#>   <chr>  <chr>    <chr>           <dbl>
#> 1 Female Ferritin Calbindin    3.66e-12
#> 2 Female Ferritin Cortisol     4.41e- 1
#> 3 Female Ferritin Insulin      8.33e- 7
#> 4 Female Ferritin Adiponectin  9.68e- 2
#> 5 Female Ferritin Leptin       7.77e- 1
#> 6 Female Ferritin Fibrinogen   4.45e- 2
```
