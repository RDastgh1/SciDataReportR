# Plot training cluster recovery after masking variables

Check whether participants stay in the same cluster when one or more
measurements are left out.

## Usage

``` r
Cluster_PlotMaskRecovery(object)
```

## Arguments

- object:

  A projection with one or more missingness patterns, or a model with
  exactly one prepared mask.

## Value

A ggplot showing per-cluster recall and precision, with the recovery
threshold, faceted by pattern when needed.

## Reading the plot

Suppose 100 participants were originally in cluster 2. When CRP is left
out, 85 stay in cluster 2 and 10 move into it from other clusters.

- **Recall** is the proportion of the original members who stayed in the
  cluster. In this example, recall is 85/100 (85%).

- **Precision** is the proportion of the new membership that came from
  the original cluster. Here, precision is 85/95 (89.5%). If nobody is
  assigned to a cluster, its precision is undefined and the bar is
  omitted.

The dashed line is the minimum recall used to flag a cluster as reliable
(default 80%). Each panel shows a different set of missing measurements.
The comparison uses training participants or a simulated reference for a
shared model. It measures agreement with the full set of measurements.

## See also

[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md),
[`Cluster_CreateShareableModel()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CreateShareableModel.md),
[`Cluster_PrepareMask()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PrepareMask.md)
