# Plot edge differences from a structure comparison

**\[superseded\]**

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) is superseded
by `x$plots$Heatmap`.

## Usage

``` r
# S3 method for class 'ClusterStructureComparison'
plot(x, cluster = NULL, labels = c("A", "B"), ...)
```

## Arguments

- x:

  A `ClusterStructureComparison`.

- cluster:

  `NULL` for the overall comparison, or a cluster label.

- labels:

  Legacy group labels, used only when rebuilding older objects.

- ...:

  Unused.

## Value

The stored ggplot heatmap.

## See also

[`Cluster_CompareStructure()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareStructure.md),
[`Cluster_CompareModels()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareModels.md)
