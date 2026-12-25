# Plot two components of an embedding

Plot two score columns from a fitted PCA, PEER, UMAP or t-SNE object.
Use a grouping variable to color participants without refitting the
model.

## Usage

``` r
PlotEmbedding(
  object,
  group_var = NULL,
  component_indices = 1:2,
  Components = lifecycle::deprecated()
)
```

## Arguments

- object:

  PCA, PEER, UMAP or t-SNE result with Scores. Grouping requires
  CombinedData.

- group_var:

  Optional numeric or categorical color column.

- component_indices:

  Two distinct score names or positions.

- Components:

  Deprecated. Use `component_indices`.

## Value

A ggplot. Missing group values never alter the fitted embedding.

## Details

The first selected score is on the x-axis and the second is on the
y-axis. For a custom scatterplot, the same coordinates are in
`object$Scores`. This function also looks up the grouping variable in
`object$CombinedData` and uses its label for the legend. Categorical
groups use
[`SciDataPalette()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataPalette.md).
Numeric measurements use a continuous color scale. Convert numeric group
codes to factors before fitting the embedding. The UMAP and t-SNE
helpers return two coordinates. For an interactive plot of three fitted
PCA components, see
[`PCA_Plot()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Plot.md).

## See also

[`PEER_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PEER_CreateObject.md),
[`PEER_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/PEER_Project.md),
[`UMAP_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/UMAP_CreateObject.md),
[`UMAP_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/UMAP_Project.md)

## Examples

``` r
# \donttest{
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Panel <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
fit <- UMAP_CreateObject(df_All, variables = vars_Panel)
PlotEmbedding(fit, group_var = "Diagnosis")

# }
```
