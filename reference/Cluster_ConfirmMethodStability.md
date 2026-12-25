# Confirm method-specific stability leaders

Repeat the stability analysis with more subsamples for the candidates
selected from
[`Cluster_CompareMethodStability()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareMethodStability.md).

## Usage

``` r
Cluster_ConfirmMethodStability(
  benchmark,
  candidates = NULL,
  confirm_resamples = 30L,
  seed = 23492L
)
```

## Arguments

- benchmark:

  A `ClusterMethodStabilityBenchmark` object.

- candidates:

  Optional candidate IDs or decision-table rows. If omitted, confirms
  the ARI-leading eligible candidate within each method variant.

- confirm_resamples:

  Number of common refits, default 30.

- seed:

  Root random seed for the refits, default 23492L.

## Value

A `ClusterMethodStabilityConfirmation` object.

## See also

[`Cluster_CompareMethodStability()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareMethodStability.md),
[`Cluster_DefaultBenchmarkCandidates()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_DefaultBenchmarkCandidates.md)
