# Model-selection table for clustering candidates

One row per candidate model with the criteria used to choose the number
of clusters, formatted for reports and slides. It shows the same metrics
as
[`Cluster_PlotFitReview()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotFitReview.md),
in the same order and labelled with the same preferred directions,
together with eligibility, the composite (AHP) recommendation and, for
SOM + Mclust, the participant cluster sizes each candidate gives.

## Usage

``` r
Cluster_ModelSelectionTable(object, metrics = NULL)
```

## Arguments

- object:

  A fitted model from a `CreateClusterModel_*()` function, or its
  candidate fit table.

- metrics:

  Metric columns to show, in column order. When `NULL`, the pipeline's
  review metrics are used, as in
  [`Cluster_PlotFitReview()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotFitReview.md).

## Value

A data frame with one row per candidate, sorted by number of clusters
and then model.

## Details

Numbers are rounded for display; use the fit table
(`ModelInfo_MClust$fit_table` for SOM + Mclust,
`ModelInfo_<Method>$fit_table` for other pipelines) for exact values.

For SOM + Mclust, `Boundary %` is the share of participants flagged as
boundary participants under soft assignment, and `Cluster sizes` lists
the number of participants in each cluster, largest first, under the
model's `assignment` rule. `Eligible` is false for candidates with fewer
SOM nodes than model_min_nodes_per_variable per clustering variable, or
fewer nodes than free mixture parameters. min_cluster_prop only flags
small clusters and never changes eligibility or recommendation. The
`AHP pick` column marks the candidate recommended by the composite
index, which is computed from z-scores across the candidates in the
table (see
[`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)).

## See also

[`Cluster_CompareModels()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareModels.md),
[`Cluster_CompareStructure()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareStructure.md),
[`Cluster_PlotFitReview()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotFitReview.md)
