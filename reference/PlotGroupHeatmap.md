# Plot group summaries as a heatmap

Supply one row per group, or specify a grouping variable to calculate
means or medians from individual observations. Use measures on a
comparable scale. The heatmap uses the original measurement scale.

## Usage

``` r
PlotGroupHeatmap(
  data,
  variable_labels = NULL,
  title = NULL,
  value_label = NULL,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  group_var = NULL,
  variables = NULL,
  statistic = c("mean", "median"),
  codebook = NULL,
  group_label = NULL
)
```

## Arguments

- data:

  Numeric matrix or data frame. Row names identify groups when group_var
  is omitted.

- variable_labels:

  Optional display labels in measurement order.

- title, value_label:

  Plot title and measurement label.

- cluster_rows, cluster_columns:

  Use hierarchical clustering to place groups or measurements with
  similar profiles next to each other. This changes the order of the
  rows or columns and keeps all groups separate.

- group_var:

  Optional grouping column. Rows without a group are excluded.

- variables:

  Measurement names. Defaults to all columns except group_var. Ordered
  measurements use level ranks (1, 2, 3, ...).

- statistic:

  Group summary, "mean" or "median". Missing measurements are excluded
  separately for each group and variable.

- codebook:

  Optional data frame with Variable and Label columns.

- group_label:

  Optional group axis or legend title.

## Value

A ggplot, or NULL for empty input.

## Reading the plot

- **Rows** show groups.

- **Columns** show measurements.

- **Color** shows the group summary or the supplied matrix value.

- **Shape and size** are fixed for the tiles.

- **Missing cells**. A missing summary means there was no usable value
  for that group and measurement.

## See also

[`AssemblePlots()`](https://rdastgh1.github.io/SciDataReportR/reference/AssemblePlots.md),
[`PlotGroupBoxplot()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotGroupBoxplot.md),
[`PlotSpiderChart()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSpiderChart.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Selected <- c("tau", "p_tau", "Osteopontin", "Ab_42", "Apolipoprotein_E")
df_All[vars_Selected] <- lapply(df_All[vars_Selected], function(x) as.numeric(scale(x)))
PlotGroupHeatmap(df_All, group_var = "Genotype", variables = vars_Selected,
                 codebook = SampleVariableTypes, value_label = "Mean Z-score",
                 cluster_rows = TRUE, cluster_columns = TRUE)
```
