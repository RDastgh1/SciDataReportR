# Plot a clustered feature-expression heatmap

Compare measurement patterns across samples. Hierarchical clustering
places samples and features with similar profiles next to each other.

## Usage

``` r
PlotFeatureHeatmap(
  data,
  variables,
  scale_rows = TRUE,
  codebook = NULL,
  sample_id = NULL
)
```

## Arguments

- data:

  Wide sample-by-feature data frame.

- variables:

  Feature columns. Ordered factors selected here use level ranks (1, 2,
  3, ...).

- scale_rows:

  Whether to z-score each feature across samples. (The name follows the
  heatmap convention in which features are the scaled features.)
  Features with no variance are shown as zero.

- codebook:

  Optional codebook.

- sample_id:

  Optional column of unique sample labels. Defaults to the row names of
  `data`.

## Value

A ggplot heatmap with samples and features in hierarchical-clustering
order.

## Reading the plot

- **Rows** show samples.

- **Columns** show features.

- **Color** shows the measurement standardized across samples by
  default.

- **Shape and size** are fixed for the tiles.

- **Missing cells**. Complete measurements are required. A constant
  feature is displayed as zero after scaling.

## See also

[`PlotFeatureGroupComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureGroupComparisons.md),
[`PlotGroupBoxplot()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotGroupBoxplot.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7")

df_Complete <- stats::na.omit(df_All[vars_Biomarkers])
PlotFeatureHeatmap(head(df_Complete, 20), vars_Biomarkers, codebook = SampleVariableTypes)
```
