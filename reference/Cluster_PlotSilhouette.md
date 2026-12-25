# Plot a silhouette profile

The classic silhouette profile: one bar per observation, sorted within
cluster, with the average silhouette width marked. Bars near zero or
below sit closer to a neighbouring cluster than their own.

## Usage

``` r
Cluster_PlotSilhouette(
  silhouette,
  title = "Silhouette profile",
  observation_unit = "Participant"
)
```

## Arguments

- silhouette:

  A
  [`cluster::silhouette()`](https://rdrr.io/pkg/cluster/man/silhouette.html)
  object or a matrix with `cluster`, `neighbor`, and `sil_width`
  columns.

- title:

  Plot title.

- observation_unit:

  Label for the observations represented by bars; defaults to
  `"Participant"`. Use `"SOM node"` for node clustering.

## Value

A `ggplot` object, or `NULL` when silhouette widths are unavailable.

## Details

Silhouette bars are sorted within clusters; the dashed line is the mean
silhouette width. Confidence figures show a curve only when enough
distinct probabilities exist; near-constant values are shown as points.

## See also

[`Cluster_PlotComposition()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotComposition.md),
[`Cluster_PlotMap()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotMap.md),
[`Cluster_PlotSplits()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotSplits.md)
