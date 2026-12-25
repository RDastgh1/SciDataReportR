# Plot feature group comparisons

Compare the distribution of each measurement across groups. Each panel
shows one feature and each point represents one observation. Features
with the same label stay in separate panels. If labels repeat, check the
variable names in the warning and update the codebook.

## Usage

``` r
PlotFeatureGroupComparisons(data, variables, group_var, codebook = NULL)
```

## Arguments

- data:

  Wide sample-by-feature data frame.

- variables:

  Feature columns. Ordered factors selected here use level ranks (1, 2,
  3, ...).

- group_var:

  Grouping column.

- codebook:

  Optional codebook.

## Value

A faceted ggplot.

## See also

[`PlotFeatureHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureHeatmap.md),
[`PlotGroupBoxplot()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotGroupBoxplot.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7")

PlotFeatureGroupComparisons(
  df_All, vars_Biomarkers, group_var = "Diagnosis", codebook = SampleVariableTypes
)
```
