# Plot Continuous Distributions

Inspect the distribution of each continuous variable before comparing
groups. Each panel combines individual observations, a boxplot and a
half violin. Use `Fill` to show groups and
`FacetLabelStyle = "label_only"` to display the labels attached by
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md).

## Usage

``` r
PlotContinuousDistributions(
  data,
  variables = NULL,
  Fill = NULL,
  Relabel = TRUE,
  FacetLabelStyle = c("auto", "both", "label_only", "variable_only"),
  ncol = 3,
  Ordinal = NULL,
  TreatOrdinalAs = "Categorical",
  DataFrame = lifecycle::deprecated(),
  Variables = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame containing the variables to be plotted.

- variables:

  Character vector of column names to plot.

- Fill:

  Optional column name for grouping.

- Relabel:

  Logical; use variable labels when available.

- FacetLabelStyle:

  One of "auto" (default: the label when the variable has one, otherwise
  the name), "both", "label_only", "variable_only". Variables with the
  same label also show their names to keep panels separate.

- ncol:

  Number of columns in the facet grid.

- Ordinal:

  TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered
  factors.

- TreatOrdinalAs:

  How ordinal variables are handled. `"Continuous"` includes their
  numeric score; `"Exclude"` omits them. `"Both"` is not meaningful for
  this plot and errors.

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

## Value

A ggplot object.

## Details

Categorical input safeguards apply to `Fill`. Numeric columns are
converted locally to factors, with a warning, only when all observed
values are finite whole-number codes and there are at most 10 distinct
non-missing values. Other numeric inputs error: explicitly convert the
column to a factor first if categorical treatment is intended (for
example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values
alone do not establish categorical meaning. Factors, character columns,
and logical columns are accepted; more than 10 observed categories warn
and continue. Entirely missing or unsupported columns error. Caller data
are unchanged, and existing restrictions on the required number of
groups still apply.

## References

Raincloud plots use
[`ggrain::geom_rain()`](https://rdrr.io/pkg/ggrain/man/geom_rain.html).

Allen M, Poggiali D, Whitaker K, Marshall TR, van Langen J, Kievit RA
(2021). Raincloud plots: a multi-platform tool for robust data
visualization. Wellcome Open Research, 4(63).
[doi:10.12688/wellcomeopenres.15191.2](https://doi.org/10.12688/wellcomeopenres.15191.2)

## See also

[`IQROutliers()`](https://rdastgh1.github.io/SciDataReportR/reference/IQROutliers.md),
[`Winsorize()`](https://rdastgh1.github.io/SciDataReportR/reference/Winsorize.md),
[`PlotSplitViolin()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSplitViolin.md),
[`PlotGroupBoxplot()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotGroupBoxplot.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

PlotContinuousDistributions(
  data = df_All, variables = c("AXL", "Adiponectin"),
  Fill = "Diagnosis", FacetLabelStyle = "label_only"
)

```
