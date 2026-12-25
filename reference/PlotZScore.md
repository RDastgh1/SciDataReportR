# Plot Z-score group differences with statistical significance

Compare group means across outcomes measured in different units. Each
outcome is standardized across all observed groups for display. Tests
use the original values.

## Usage

``` r
PlotZScore(
  data,
  TargetVar,
  variables,
  VariableCategories = NULL,
  Relabel = TRUE,
  sort = TRUE,
  RemoveXAxisLabels = TRUE,
  Ordinal = NULL,
  TreatOrdinalAs = "Continuous",
  Parametric = TRUE,
  alternative = c("two.sided", "greater", "less"),
  SigP_YCoord = 1.5,
  SigFDR_YCoord = 1.6,
  Data = lifecycle::deprecated(),
  Variables = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue",
  CategoryColumn = "Category"
)
```

## Arguments

- data:

  A data frame containing the data to be analyzed.

- TargetVar:

  A string specifying the column name of the grouping variable.

- variables:

  A vector of strings specifying the column names of the variables to be
  analyzed.

- VariableCategories:

  A codebook with a `Variable` column, a vector named by variable, or a
  vector in the same order as the requested variables.

- Relabel:

  Logical; if TRUE, variables will be relabeled using their labels from
  the data frame.

- sort:

  Logical; if TRUE, variables will be sorted by category and p-value.

- RemoveXAxisLabels:

  Hide the individual variable labels on the x-axis. The axis has no
  title in either setting. For large panels, use
  `plotly::ggplotly(p_Zscore, tooltip = "text")` on the returned plot to
  see each label, group, sample size and mean on hover.

- Ordinal:

  TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered
  factors.

- TreatOrdinalAs:

  How ordinal variables are handled. This numeric plot accepts
  `"Continuous"` or `"Exclude"`.

- Parametric:

  Logical; if TRUE, Welch tests (t-test/ANOVA) will be used; otherwise,
  non-parametric tests (Wilcoxon/Kruskal-Wallis) will be used.

- alternative:

  Hypothesis alternative for two-group tests. `"greater"` tests whether
  the second group factor level is greater than the first.

- SigP_YCoord:

  Numeric; the y-coordinate for marking significant p-values.

- SigFDR_YCoord:

  Numeric; the y-coordinate for marking significant FDR-adjusted
  p-values.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  With `"PValue"` (the default), blue stars mark raw p-values below
  `Pthresh`. Green stars mark p-values below the same threshold after
  Benjamini-Hochberg correction across testable outcomes. A biomarker
  can have both stars. Use `"PValueFDR"` to show only the green stars.

- CategoryColumn:

  Column in the codebook used to color the points. Defaults to
  `"Category"`. Use `"Subcategory"` for the biomarker examples.

## Value

A ggplot showing mean Z-scores by group. Use `p$Results` to check sample
sizes, p-values and failed tests. `p$Metadata` records the analysis
settings. A group with one observation has no estimated standard error.

## Details

Each outcome uses finite observations with known groups. Tests use
original values and the plot uses pooled Z-scores. Two observed groups
use the shared pairwise engine. Larger comparisons use Welch ANOVA or
Kruskal-Wallis. Singleton groups have no standard error. Failed tests
retain a reason.

Categorical input safeguards apply to `TargetVar`. Numeric columns are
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

## References

Two-group comparisons use
[`stats::t.test()`](https://rdrr.io/r/stats/t.test.html) or
[`stats::wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html). With
more groups, the tests use
[`stats::oneway.test()`](https://rdrr.io/r/stats/oneway.test.html) or
[`stats::kruskal.test()`](https://rdrr.io/r/stats/kruskal.test.html).

R Core Team (2026). R: A Language and Environment for Statistical
Computing. R Foundation for Statistical Computing, Vienna, Austria.

## See also

[See full
example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html)

[`PlotBetaProfile()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotBetaProfile.md)
to plot standardized regression coefficients for a continuous outcome,
[`MScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/MScore_CreateObject.md),
[`ZScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_CreateObject.md),
[`ZScore_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_Project.md)

## Examples

``` r
library(dplyr)

data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

p <- PlotZScore(
  data = df_All, TargetVar = "Diagnosis",
  variables = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7"),
  VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory",
  RemoveXAxisLabels = FALSE
)
p

# In an interactive session, hover over each group mean to check its SE and N.
if (interactive() && requireNamespace("plotly", quietly = TRUE)) {
  plotly::ggplotly(p, tooltip = "text")
}
p$Results %>% dplyr::select(Outcome, N, PValue, PValueFDR)
#> # A tibble: 8 × 4
#>   Outcome         N      PValue  PValueFDR
#>   <chr>       <int>       <dbl>      <dbl>
#> 1 Ferritin      333 0.0426      0.0853    
#> 2 Calbindin     333 0.101       0.116     
#> 3 Cortisol      333 0.00112     0.00298   
#> 4 Insulin       333 0.290       0.290     
#> 5 Adiponectin   333 0.0539      0.0862    
#> 6 Leptin        333 0.0940      0.116     
#> 7 Fibrinogen    333 0.00000755  0.0000302 
#> 8 MMP7          333 0.000000900 0.00000720
```
