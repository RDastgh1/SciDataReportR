# Compare two groups across several variables

Plot p-values or effect sizes from
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md).
On a signed axis, positive values indicate higher values or ranks in the
second group. Shape shows the selected p-value category. Color shows the
variable category if supplied, or the BH-adjusted p-value category. Set
`PVar = "PValueFDR"` for BH-adjusted log axes, shapes and labels.

## Usage

``` r
Plot2GroupStats(
  data,
  variables = NULL,
  VariableCategories = NULL,
  impClust,
  normalClust,
  group_var,
  max_missing = 0.8,
  max_levels = 10,
  label_q = lifecycle::deprecated(),
  x_axis = c("signed_logp", "signed_effect", "effect", "logp"),
  sort_by = c("q", "p", "effect", "signed_logp", "signed_effect", "none"),
  mct_args = list(),
  palette = NULL,
  point_size = 3.5,
  Data = lifecycle::deprecated(),
  Variables = lifecycle::deprecated(),
  GroupVar = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue",
  missing_threshold = lifecycle::deprecated(),
  TreatOrdinalAs = "Categorical",
  continuity_correction = FALSE,
  CategoryColumn = "Category"
)
```

## Arguments

- data:

  A data frame or a saved two-group
  [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
  result. A saved comparison supplies the group order, tests, effect
  sizes and adjusted p-values. Use `variables` to plot a subset.

- variables:

  character vector of variables to analyze

- VariableCategories:

  A codebook with a `Variable` column, a vector named by variable, or a
  vector in the same order as the requested variables.

- impClust, normalClust:

  Select the two groups in raw data. Factors keep their level order. For
  character groups the order is `normalClust`, then `impClust`. Omit
  both arguments when plotting a saved comparison.

- group_var:

  column name in `Data` holding the group labels

- max_missing:

  drop vars with \> this fraction missing (default 0.80)

- max_levels:

  drop factors with \> this many levels (default 10)

- label_q:

  Deprecated. Use `Pthresh` and choose the p-value column with `PVar`.

- x_axis:

  one of c("signed_logp","signed_effect","effect","logp")

- sort_by:

  one of c("q","p","effect","signed_logp","signed_effect","none")

- mct_args:

  Additional arguments for
  [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
  with raw data, such as `list(covariates = "age")`. Include the
  covariates in `data`. Only list the outcomes in `variables`.

- palette:

  Optional paletteer palette string for category colors. When `NULL`
  (the default), the SciDataReportR palette is used. Passing a paletteer
  string such as `"pals::alphabet"` still works as before.

- point_size:

  numeric constant for point size (default 3.5)

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

- GroupVar:

  **Deprecated** (since 19.15.0). Use `group_var` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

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

A list with the plot, table, pvaltable, data_used, Results and Metadata.
For saved comparisons `data_used` is NULL. Use `$Results` for the
original estimates and p-values. Outcomes without a direction are
omitted from signed axes. Use `x_axis = "logp"` to include them.

## Details

The default x-axis shows signed -log10(p). Use `x_axis = "logp"` to
include categorical tests. For an overall comparison across three or
more groups, use
[`PlotPValueComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPValueComparisons.md).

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

Group comparisons use
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md),
which builds its summary table with `gtsummary`.

Sjoberg D, Whiting K, Curry M, Lavery J, Larmarange J (2021).
Reproducible Summary Tables with the gtsummary Package. The R Journal,
13(1), 570-580.
[doi:10.32614/RJ-2021-053](https://doi.org/10.32614/RJ-2021-053)

## See also

[`PlotPValueComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPValueComparisons.md),
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("Ferritin", "Leptin", "Insulin", "IL_6", "IL_8", "MMP7")
comparison <- MakeComparisonTable(df_All, "Diagnosis", vars_Biomarkers)
result <- Plot2GroupStats(
  comparison, x_axis = "signed_effect", PVar = "PValueFDR",
  VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory"
)
result$plot

result$pvaltable
#> # A tibble: 6 × 17
#>   variable label    p.value q.value effect_size es_method effect_abs effect_sign
#>   <chr>    <chr>      <dbl>   <dbl>       <dbl> <chr>          <dbl>       <dbl>
#> 1 MMP7     Matrix … 9.00e-7 5.40e-6     0.567   |d|          0.567             1
#> 2 Ferritin Ferritin 4.26e-2 8.53e-2     0.261   |d|          0.261             1
#> 3 IL_8     Interle… 3.18e-2 8.53e-2     0.284   |d|          0.284             1
#> 4 Leptin   Leptin   9.40e-2 1.41e-1     0.204   |d|          0.204            -1
#> 5 Insulin  Insulin  2.90e-1 3.47e-1     0.137   |d|          0.137            -1
#> 6 IL_6     Interle… 9.84e-1 9.84e-1     0.00314 |d|          0.00314           1
#> # ℹ 9 more variables: signed_es <dbl>, SelectedP <dbl>, logp <dbl>,
#> #   signed_logp <dbl>, SigP <fct>, SigQ <fct>, Category <chr>,
#> #   display_label <fct>, xvar <dbl>
```
