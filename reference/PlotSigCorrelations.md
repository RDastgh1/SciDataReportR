# Plot Significant Correlations

Plot the pairs that meet the p-value threshold in
[`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md).
For unadjusted Pearson correlations without a grouping variable, this
function wraps
[`ggstatsplot::ggscatterstats()`](https://www.indrapatil.com/ggstatsplot/reference/ggscatterstats.html).
Other plots use ggplot2.

## Usage

``` r
PlotSigCorrelations(
  data,
  CorrelationHeatmapObject,
  PVar = "PValue",
  Pthresh = 0.05,
  DataFrame = lifecycle::deprecated(),
  selected_pairs = NULL,
  group_var = NULL
)
```

## Arguments

- data:

  The dataset used to generate the scatterplots.

- CorrelationHeatmapObject:

  The output of the PlotCorrelationsHeatmap function.

- PVar:

  P-value column used to filter significance. Defaults to raw
  `"PValue"`; use `"PValueFDR"` for BH-adjusted selection.

- Pthresh:

  The significance threshold (default is 0.05).

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

- selected_pairs:

  Optional data frame with `XVar` and `YVar` columns; restricts plots to
  those pairs that also meet the P-value threshold.

- group_var:

  Optional categorical variable for point colors. In this mode the line
  is a pooled ordinary least-squares fit, and the displayed association
  remains the one calculated in the supplied heatmap object.

## Value

A list of scatterplot objects for significant correlations.

## Details

Each pair appears once. Adjusted plots show the residuals used in the
selected heatmap, including rank transformation for partial Spearman.
The data must reproduce the heatmap estimate and complete-case count.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

Patil I (2021). Visualizations with statistical details: The
'ggstatsplot' approach. Journal of Open Source Software, 6(61), 3167.
[doi:10.21105/joss.03167](https://doi.org/10.21105/joss.03167)

## See also

[`PlotCorrelationComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationComparisons.md),
[`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md),
[`PlotSplitCorrelationHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSplitCorrelationHeatmap.md)

## Examples

``` r
# \donttest{
# Build a correlation heatmap, then plot the significant pairs. Keep the
# predictor and outcome sets disjoint so no variable is correlated with
# itself.
ch <- PlotCorrelationsHeatmap(
  mtcars,
  predictor_vars = c("wt", "hp", "disp"),
  outcome_vars = c("mpg", "qsec")
)

plots <- PlotSigCorrelations(mtcars, ch)

# Display the first significant-correlation scatterplot
plots[[1]]

# }
```
