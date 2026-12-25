# Plot pathway enrichment from a standardized results table

Plot enrichment results from a table with one row per pathway or pathway
and outcome. Use a matrix to compare effects across outcomes.

## Usage

``` r
Pathway_PlotEnrichment(
  data,
  pathway_var,
  effect_var,
  metric_var = "FDR",
  plot_type = c("bubble", "barplot", "matrix", "volcano"),
  size_var = NULL,
  outcome_var = NULL,
  outline_metric = metric_var,
  cutoff = 0.05,
  signed = FALSE,
  fill_var = metric_var,
  outline_width = 0.65,
  tooltip_var = NULL,
  reorder = TRUE,
  collection_var = NULL,
  max_pathways = NULL,
  wrap_width = NULL,
  limits = NULL
)
```

## Arguments

- data:

  One row per pathway or pathway and outcome.

- pathway_var, effect_var, metric_var:

  Display label, numeric effect and significance columns.

- plot_type:

  Plot geometry.

- size_var, outcome_var:

  Optional size column or required matrix outcome column.

- outline_metric, cutoff:

  Significance column and inclusive threshold for outlines.

- signed:

  Draw a zero reference for signed bar plots.

- fill_var:

  Column used for bar color.

- outline_width:

  Width of significant bar borders. Specify explicitly to outline
  significant points.

- tooltip_var:

  Optional tooltip for interactive conversion.

- reorder:

  Order by effect for dot and bar plots.

- collection_var:

  Optional column to split into a named plot list.

- max_pathways, wrap_width:

  Maximum unique sets ordered by lowest metric and optional label width.

- limits:

  Optional list of manual `x_limits`, `y_limits`, `size_limits` and
  `color_limits`. For automatic limits across panels, use
  [`AssemblePlots()`](https://rdastgh1.github.io/SciDataReportR/reference/AssemblePlots.md).

## Value

A ggplot without filtering the supplied results.

## Reading the plot

- **Rows** show pathways in matrix mode.

- **Columns** show outcomes in matrix mode.

- **Color** shows the value in `effect_var`.

- **Shape and size** are fixed for the tiles.

- **Missing cells**. Supply one row per pathway and outcome. Absent
  combinations have no tile.

## See also

[`Pathway_CalculateOverlap()`](https://rdastgh1.github.io/SciDataReportR/reference/Pathway_CalculateOverlap.md),
[`Pathway_PlotOverlapNetwork()`](https://rdastgh1.github.io/SciDataReportR/reference/Pathway_PlotOverlapNetwork.md)

## Examples

``` r
df_Results <- data.frame(Pathway = c("Inflammation", "Complement"),
  NES = c(1.9, -1.4), FDR = c(0.01, 0.12))
Pathway_PlotEnrichment(df_Results, "Pathway", "NES", plot_type = "barplot")
```
