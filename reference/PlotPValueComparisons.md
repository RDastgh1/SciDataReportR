# Plot P-Value Comparisons

Plot p-values or effect sizes from
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md).
By default, outcomes with smaller p-values appear farther to the right.

## Usage

``` r
PlotPValueComparisons(
  data,
  group_var,
  variables = NULL,
  VariableCategories = NULL,
  Relabel = TRUE,
  alternative = c("two.sided", "greater", "less"),
  IncludeTrendSymbol = FALSE,
  Data = lifecycle::deprecated(),
  GroupVariable = lifecycle::deprecated(),
  Variables = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue",
  x_axis = c("logp", "signed_logp", "effect", "signed_effect"),
  sort_by = c("none", "p", "q", "effect"),
  max_missing = 1,
  max_levels = Inf,
  missing_threshold = lifecycle::deprecated(),
  TreatOrdinalAs = "Categorical",
  continuity_correction = FALSE,
  CategoryColumn = "Category"
)
```

## Arguments

- data:

  A data frame or a completed
  [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
  result. For a saved comparison, specify only display options and the
  outcomes to plot. Selecting a subset retains the original adjusted
  p-values.

- group_var:

  Character string specifying the name of the column in `data` that
  contains the group labels.

- variables:

  Column names to compare. The default uses all columns except
  `group_var`. Select outcomes explicitly to keep IDs and administrative
  fields out of the tests.

- VariableCategories:

  A codebook with a `Variable` column, a vector named by variable, or a
  vector in the same order as the requested variables.

- Relabel:

  Use attached variable labels on the y-axis and for significant points.
  Variables without labels retain their names.

- alternative:

  Hypothesis alternative for two-group tests. `"greater"` tests whether
  the second group factor level is greater than the first.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- GroupVariable:

  **Deprecated** (since 19.15.0). Use `group_var` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

- x_axis:

  Use `"logp"` for the negative log10 of the selected p-value or
  `"effect"` for the effect size. With two groups and continuous
  outcomes, use `"signed_logp"` or `"signed_effect"` to show direction.
  Positive values indicate higher values or ranks in the second factor
  level.

- sort_by:

  Keep the input order (`"none"`), put the smallest raw (`"p"`) or
  BH-adjusted (`"q"`) p-values first, or put the largest effect sizes
  first (`"effect"`).

- max_missing:

  Exclude outcomes with a proportion missing above this value,
  calculated among rows with a known group. Default is 1.

- max_levels:

  Maximum number of observed categories for a categorical outcome. The
  default (`Inf`) applies no limit.

- missing_threshold:

  Deprecated. Use `max_missing`.

- TreatOrdinalAs:

  Use ordered levels as groups for outcomes by default. Use
  `"Continuous"` to analyze their ranks (1, 2, 3, ...), or `"Both"` to
  return separate categorical and rank results.

- continuity_correction:

  Apply Yates' correction to two-by-two chi-squared p-values (default
  `FALSE`). This does not affect Cramer's V or Fisher's exact test. Use
  the same setting when comparing functions.

- CategoryColumn:

  Column in the codebook used to color the points. Defaults to
  `"Category"`. Use `"Subcategory"` for the biomarker examples.

## Value

A ggplot. Use `p$Results` for raw and BH-adjusted p-values, `p$Metadata`
for analysis settings and `p$ComparisonTable` for the underlying table
when comparisons were run.

## Details

Use this function for two or more groups. With three or more groups,
each point summarizes the overall group comparison. Use
[`Plot2GroupStats()`](https://rdastgh1.github.io/SciDataReportR/reference/Plot2GroupStats.md)
to compare two selected groups and return the table with the plot.

Set `PVar = "PValueFDR"` to use BH-adjusted p-values for point shapes,
labels and the log p-value axis. Adjustment includes all testable
outcomes retained after filtering. Effect sizes are unchanged by this
setting. Raw data use Cohen's d for two groups and Cohen's f for three
or more. Saved comparisons retain the original method, including
rank-biserial correlation for two-group Wilcoxon tests. Categorical
outcomes use Cramer's V. Use an unsigned axis to include results without
a direction. Check the measure before comparing effect sizes across
outcomes. Numeric outcomes with only two observed values are
categorical. To show very small p-values on a finite axis, the plot uses
`.Machine$double.xmin` as a lower bound. The table retains the original
values.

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

## Missing results

The plot omits rows without a finite value for the selected axis or
p-value. Look in `Results` and `Metadata$Failed` for unavailable tests.
`Metadata$Adjustment` gives the original correction and family sizes.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

The group comparisons were inspired by
[`arsenal::tableby()`](https://mayoverse.github.io/arsenal/reference/tableby.html).
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
calculates the p-values shown in the plot.

Heinzen E, Sinnwell J, Atkinson E, Gunderson T, Dougherty G (2021).
arsenal: An Arsenal of 'R' Functions for Large-Scale Statistical
Summaries. R package version 3.6.3.
[doi:10.32614/CRAN.package.arsenal](https://doi.org/10.32614/CRAN.package.arsenal)

## See also

[`Plot2GroupStats()`](https://rdastgh1.github.io/SciDataReportR/reference/Plot2GroupStats.md),
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)

## Examples

``` r
comparison <- MakeComparisonTable(iris, "Species", names(iris)[1:4])
PlotPValueComparisons(comparison, variables = names(iris)[1:2], PVar = "PValueFDR")

library(dplyr)

data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

p <- PlotPValueComparisons(
  data = df_All, group_var = "Diagnosis",
  variables = c("Ferritin", "Adiponectin", "IL_6", "IL_8", "MMP7"),
  VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory",
  PVar = "PValueFDR"
)
p

p$Results %>% dplyr::select(Outcome, PValue, PValueFDR, Significant)
#> # A tibble: 5 × 4
#>   Outcome          PValue  PValueFDR Significant
#>   <chr>             <dbl>      <dbl> <lgl>      
#> 1 Ferritin    0.0426      0.0674     FALSE      
#> 2 Adiponectin 0.0539      0.0674     FALSE      
#> 3 IL_6        0.984       0.984      FALSE      
#> 4 IL_8        0.0318      0.0674     FALSE      
#> 5 MMP7        0.000000900 0.00000450 TRUE       

PlotPValueComparisons(df_All, "Diagnosis", c("AXL", "Adiponectin"),
  x_axis = "signed_effect", sort_by = "effect", PVar = "PValueFDR")
```
