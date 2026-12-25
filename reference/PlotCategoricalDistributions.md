# Plot categorical distributions

Plot the distributions of categorical variables in a data frame.

## Usage

``` r
PlotCategoricalDistributions(
  data,
  variables = NULL,
  Relabel = TRUE,
  Ordinal = NULL,
  TreatOrdinalAs = "Categorical",
  LabelType = "percent",
  MissingLabel = "Missing",
  DataFrame = lifecycle::deprecated(),
  Variables = lifecycle::deprecated(),
  Output = c("plot", "data")
)
```

## Arguments

- data:

  The data frame containing the variables to be plotted.

- variables:

  Optional. A character vector specifying the names of the categorical
  variables to be plotted. If NULL, categorical variables are
  automatically detected.

- Relabel:

  Use attached labels when available. Variables with the same label also
  show their names so each variable has a separate bar.

- Ordinal:

  TRUE uses `TreatOrdinalAs = "Categorical"`. FALSE excludes ordered
  factors.

- TreatOrdinalAs:

  How ordinal variables are handled. This categorical plot accepts
  `"Categorical"` or `"Exclude"`.

- LabelType:

  Character. Either "percent" or "count", indicating what should be
  shown on the x-axis and inside the bars.

- MissingLabel:

  Character label to use for missing values.

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

- Output:

  Use `"plot"` for a stacked bar plot or `"data"` for frequencies.

## Value

A ggplot by default. With `Output = "data"`, a tibble with one row per
observed level, the variable name and label, count, percentage, missing
count and missing percentage. Percentages use all rows and range from 0
to 100. `IsMissing` distinguishes missing observations from a category
named "Missing".

## Details

Categorical input safeguards apply to categorical `variables`. Numeric
columns are converted locally to factors, with a warning, only when all
observed values are finite whole-number codes and there are at most 10
distinct non-missing values. Other numeric inputs error: explicitly
convert the column to a factor first if categorical treatment is
intended (for example, `df_All$cohort <- factor(df_All$cohort)`). Few
unique values alone do not establish categorical meaning. Factors,
character columns, and logical columns are accepted; more than 10
observed categories warn and continue. Entirely missing or unsupported
columns error. Caller data are unchanged, and existing restrictions on
the required number of groups still apply.

## References

This plot was inspired by
[`inspectdf::inspect_cat()`](https://alastairrushworth.com/inspectdf/reference/inspect_cat.html)
and
[`inspectdf::show_plot()`](https://alastairrushworth.com/inspectdf/reference/show_plot.html).

Rushworth A (2024). inspectdf: Inspection, Comparison and Visualisation
of Data Frames. R package version 0.0.12.1.
[doi:10.32614/CRAN.package.inspectdf](https://doi.org/10.32614/CRAN.package.inspectdf)

## See also

[`CreateSummaryTable()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateSummaryTable.md),
[`PlotContinuousDistributions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotContinuousDistributions.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

PlotCategoricalDistributions(
  df_All,
  variables = c("Diagnosis", "Genotype")
)


df_Frequencies <- PlotCategoricalDistributions(
  df_All, variables = c("Diagnosis", "Genotype"), Output = "data"
)
df_Frequencies
#> # A tibble: 8 × 8
#>   Variable  Label     Level    IsMissing     N Percent MissingN MissingPercent
#>   <chr>     <chr>     <chr>    <lgl>     <int>   <dbl>    <int>          <dbl>
#> 1 Diagnosis Diagnosis Control  FALSE       242  72.7          0              0
#> 2 Diagnosis Diagnosis Impaired FALSE        91  27.3          0              0
#> 3 Genotype  Genotype  E3E3     FALSE       167  50.2          0              0
#> 4 Genotype  Genotype  E3E4     FALSE       106  31.8          0              0
#> 5 Genotype  Genotype  E2E3     FALSE        37  11.1          0              0
#> 6 Genotype  Genotype  E4E4     FALSE        13   3.90         0              0
#> 7 Genotype  Genotype  E2E4     FALSE         8   2.40         0              0
#> 8 Genotype  Genotype  E2E2     FALSE         2   0.601        0              0
```
