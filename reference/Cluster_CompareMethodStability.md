# Compare projectable clustering methods with common participant subsamples

Fits each requested candidate on the same full reference cohort, then on
identical 90% participant subsamples. Every refit is projected to the
full complete reference cohort before participant-level agreement is
calculated. This makes ARI comparable across clustering methods rather
than comparing only participants retained by a particular refit.

## Usage

``` r
Cluster_CompareMethodStability(
  data,
  variables,
  candidates = NULL,
  stability_resamples = 10L,
  seed = 23492L,
  seed_stability = seed,
  stability_cores = NULL,
  subsample_fraction = 0.9,
  keep_models = FALSE,
  stability_seed = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame containing the clustering variables.

- variables:

  Numeric clustering variables.

- candidates:

  A candidate specification data frame. `NULL` constructs the planned
  SOM/Mclust, Mclust, K-means, HDBSCAN, and Ward-plus-random-forest
  candidate set. See
  [`Cluster_DefaultBenchmarkCandidates()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_DefaultBenchmarkCandidates.md).

- stability_resamples:

  Number of common 90% subsample refits. Defaults to 10 for screening.
  `0` skips refits: each candidate is fitted once and its native metrics
  are reported, with stability columns and ranks `NA`.

- seed:

  Root random seed, default 23492L.

- seed_stability:

  Seed used to generate the shared participant draws.

- stability_cores:

  Optional number of parallel workers.

- subsample_fraction:

  Proportion of complete reference participants retained in each refit.

- keep_models:

  Logical; retain full-data reference models in the screen result.
  Defaults to `FALSE` to avoid holding one large model per candidate.
  Confirmation always retains its selected projectable models.

- stability_seed:

  Deprecated alias for `seed_stability`.

## Value

A `ClusterMethodStabilityBenchmark` object with `decision_table`,
`replicates`, shared `subsamples`, `participant_inclusion`, and
full-data `models`. With `keep_models = FALSE`, `models` is an empty
list.

## Details

Candidate rows use `Method` values `"som_mclust"`, `"mclust"`,
`"kmeans"`, `"hdbscan"`, or `"ward_rf"`. K-based candidates require
`Classes`; mixture candidates also require `Model`. SOM candidates use
`NodeWeighting`, `SOM_XDim`, `SOM_YDim`, and `SOM_Topology`; HDBSCAN
uses `MinPts` and `Epsilon`; and Ward-plus-RF uses `WardN` and
`RF_Trees`. Full benchmarks near 20,000 participants can be slow and
memory-intensive. HDBSCAN and Ward + RF allocate pairwise structures and
are automatically serial under the memory policy; use a small, reviewed
candidate table for large cohorts.

## References

[`mclust::adjustedRandIndex()`](https://mclust-org.github.io/mclust/reference/adjustedRandIndex.html)
compares cluster assignments. The Ward approximation uses `ranger` and,
when available, `fastcluster`.

Scrucca L, Fraley C, Murphy TB, Raftery AE (2023). Model-Based
Clustering, Classification, and Density Estimation Using mclust in R.
Chapman and Hall/CRC. ISBN 978-1032234953.
[doi:10.1201/9781003277965](https://doi.org/10.1201/9781003277965)

Wright MN, Ziegler A (2017). ranger: A Fast Implementation of Random
Forests for High Dimensional Data in C++ and R. Journal of Statistical
Software, 77(1), 1-17.
[doi:10.18637/jss.v077.i01](https://doi.org/10.18637/jss.v077.i01)

Müllner D (2013). fastcluster: Fast Hierarchical, Agglomerative
Clustering Routines for R and Python. Journal of Statistical Software,
53(9), 1-18.
[doi:10.18637/jss.v053.i09](https://doi.org/10.18637/jss.v053.i09)

## See also

[`Cluster_ConfirmMethodStability()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_ConfirmMethodStability.md),
[`Cluster_DefaultBenchmarkCandidates()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_DefaultBenchmarkCandidates.md)
