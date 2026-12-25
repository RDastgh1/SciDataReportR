# Compare fitted clustering models and projected cohorts in separate tables

Compare cluster sizes and fit across training models. Review projected
cohorts separately to see how well new participants match the training
groups.

## Usage

``` r
Cluster_CompareModels(..., reference = NULL, match = c("auto", "row"))
```

## Arguments

- ...:

  Uniquely named fitted CreateClusterModel\_\* models or Cluster_Project
  results. Rows retain the supplied order; no user-side list is
  required.

- reference:

  Optional fitted reference model for adjusted Rand index (ARI)
  comparisons. NULL leaves ARI unavailable; projections never get ARI.

- match:

  Alignment mode: auto (default) uses unique explicit IDs when both fits
  have them, otherwise equal-N row order. row forces equal-N row order
  even across different variable sets. Invalid/conflicting explicit IDs
  in auto mode make ARI unavailable, rather than falling back silently.

## Value

A ClusterModelComparison list with fitted and projected tibbles. fitted
has Model, N, Clusters and ARI. projected has Model, N, Clusters,
Typical, Unusual, Outlier, Clear, Uncertain, NotAssessed and
TopDriftVariable. Counts are integer; Clusters lists sizes in numbered
order, noise 0 first. All-NA columns are dropped. Empty tables retain
Model/N/Clusters schema. attr(result, "notes") contains aggregated
matching methods and exceptional noise/exclusion/unavailable-ARI notes;
print() displays both tables; notes remain available via attr().

## Details

An explicit fitted reference is required for ARI; reference = NULL omits
an all-NA ARI column. Projections never receive ARI. Matching compares
jointly assigned people, including noise 0 as a reported label. Row
order assumes identity and is identified in the footnotes. Different
person counts, invalid explicit IDs, or fewer than two joint assignments
give NA ARI. Missing assignments are excluded; identical degenerate
partitions have ARI 1. N includes incomplete rows. Projection counts
omit unavailable values; TopDriftVariable is the largest positive excess
contribution label (or name). No positive excess gives NA. The function
does not refit or recommend models.

## References

[`mclust::adjustedRandIndex()`](https://mclust-org.github.io/mclust/reference/adjustedRandIndex.html)
compares the two sets of cluster assignments.

Scrucca L, Fraley C, Murphy TB, Raftery AE (2023). Model-Based
Clustering, Classification, and Density Estimation Using mclust in R.
Chapman and Hall/CRC. ISBN 978-1032234953.
[doi:10.1201/9781003277965](https://doi.org/10.1201/9781003277965)

## See also

[`Cluster_CompareStructure()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareStructure.md),
[`Cluster_ModelSelectionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_ModelSelectionTable.md),
[`Cluster_PlotFitReview()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotFitReview.md)
