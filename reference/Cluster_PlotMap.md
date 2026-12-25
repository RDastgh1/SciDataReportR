# Plot a two-dimensional cluster review map

Cluster assignments in a two-dimensional review space. The space is
frozen at training time and reused for projection so training and
projected cases are directly comparable. It is a display space only and
does not affect the clustering itself.

## Usage

``` r
Cluster_PlotMap(
  data,
  x,
  y,
  ClusterVar = "Cluster",
  centroids = NULL,
  title = "Cluster review map",
  xlab = NULL,
  ylab = NULL,
  noise_label = 0L
)
```

## Arguments

- data:

  Data frame containing coordinates and a cluster column.

- x, y:

  Coordinate variable names.

- ClusterVar:

  Cluster column name.

- centroids:

  Optional data frame of centroid coordinates in the same two columns,
  overlaid as crosses.

- title, xlab, ylab:

  Plot annotations.

- noise_label:

  Cluster value treated as noise, or `NULL` to disable.

## Value

A `ggplot` object.

## See also

[`Cluster_PlotComposition()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotComposition.md),
[`Cluster_PlotSilhouette()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotSilhouette.md),
[`Cluster_PlotSplits()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotSplits.md)
