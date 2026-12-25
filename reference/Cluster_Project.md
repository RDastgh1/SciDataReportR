# Assign new participants to an existing cluster solution

Use a finalized model to assign new participants to clusters. The
original scaling, model parameters and cluster definitions are retained.
Check how well participants fit their assigned clusters and whether the
new cohort differs from the training cohort.

## Usage

``` r
Cluster_Project(object, data, ..., vars_cluster = NULL, min_observed = 0.5)

# S3 method for class 'Pipeline_SOM_MClust'
Cluster_Project(
  object,
  data,
  ClusterVariableName = NULL,
  unusual_alpha = 0.01,
  outlier_alpha = 0.001,
  group_screen_alpha = 0.05,
  novel_group_min_n = 10L,
  novel_group_min_screens = 2L,
  novel_group_min_overlap = 0.5,
  benchmark_resamples = 500L,
  structure_test = TRUE,
  structure_n_perm = 2000L,
  seed = 23492L,
  missing_variables = NULL,
  mask_recovery_threshold = 0.8,
  vars_cluster = NULL,
  min_observed = 0.5,
  ...
)
```

## Arguments

- object:

  A finalized model from a `CreateClusterModel_*` function or a copy
  created with
  [`Cluster_CreateShareableModel()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CreateShareableModel.md).

- data:

  A data frame with one row per participant. Use the same units and
  factor levels as in training. For a model fitted to precomputed
  z-scores, supply scores calculated using the training means and SDs.

- ...:

  Additional options for the fitted method. The SOM + Mclust options
  below apply to
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  models.

- vars_cluster:

  NULL uses training variable names. An unnamed character vector
  supplies data column names in training order. A named vector maps
  model variable names to data columns; unspecified variables retain
  their training names. Absent columns are detected automatically.
  Mapping is saved in Specification\$projection\$vars_cluster.
  Model-named scoring columns in the result contain the mapped values,
  including when names are swapped.

- min_observed:

  Minimum proportion of model variables observed per person (default
  0.5). At least two variables are also required. People below either
  threshold remain `Not mapped (incomplete data)`.

- ClusterVariableName:

  Optional name for the cluster column; defaults to
  `object$ClusterVariableName`. If that column already exists in `data`
  it is overwritten (with a message).

- unusual_alpha:

  Person-level distance-fit threshold (default 0.01). DistanceFit is
  Typical above this cutoff, Unusual up to it, or Outlier below
  outlier_alpha. Independent of the new-group screen.

- outlier_alpha:

  Person-level outlier threshold (default 0.001), no larger than
  unusual_alpha. Below empirical resolution, uses the minimum NoveltyP
  tail instead, with a message and an explicit Specification rule.

- group_screen_alpha:

  Per-person screen that feeds the group search (default 0.05): people
  with `NoveltyP <= group_screen_alpha` are `Flag_Unusual`. Pooling
  weakly unusual people is how a group can be detected even when no
  member is an individual outlier.

- novel_group_min_n:

  Minimum number of unusual participants in a candidate group for SOM +
  Mclust.

- novel_group_min_screens:

  Positive integer number of qualifying screen levels required for a
  candidate group, including its own (default 2).

- novel_group_min_overlap:

  Overlap required between qualifying groups: intersection divided by
  the smaller membership, in (0, 1\] (default 0.5).

- benchmark_resamples:

  Positive integer replacement draws for size-matched no-shift effect
  ranges (default 500); no maps or mixtures are refitted.

- structure_test:

  Logical; test whether markers relate to each other as in training
  (default `TRUE`). See
  [`Cluster_CompareStructure()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareStructure.md).
  Adds `ProjectionFit$structure` (overall and within-cluster network
  comparisons) and a "Marker structure" row to `cohort_shift`, whose
  no-shift range is 0 to the 95th percentile of the largest edge
  difference across size-ratio-matched training splits. Rank
  correlations ignore marker level and scale, so this test can flag
  cohorts the distance tests pass. Without training rows, projection
  warns and skips the permutation test. An exported network can still
  provide a descriptive comparison.

- structure_n_perm:

  Permutations for the structure test (default 2000).

- seed:

  Root projection seed (default 23492L). Novelty uses this seed and
  benchmark uses seed + 934523 (modulo the largest R integer). The
  caller's random stream is restored. Stored only in
  Specification\$seed; derived seeds are only in Specification\$seeds.

- missing_variables:

  Deprecated in 21.38.0. Retained for one version; supplying it emits a
  message and does not change automatic masking.

- mask_recovery_threshold:

  Per-cluster reference recall required for recovery (default 0.8).
  Failed clusters set `Flag_UnreliableCluster`.

## Value

A list with `DataWithClusters` (all input rows in their original order,
cluster assignments and participant diagnostics) and `ProjectionFit`
(summaries, plots and method-specific diagnostics). The available fields
depend on the fitted model. See
[cluster-projection-diagnostics](https://rdastgh1.github.io/SciDataReportR/reference/cluster-projection-diagnostics.md)
for the statistical methods. For models fitted without a SOM, see the
output section of the fitting function, for example
[`CreateClusterModel_KMeans()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_KMeans.md).

## Matching variables

Column names can differ between cohorts. For example, if `CRP` was
called `CRP_mg_L` in the new data, use
`vars_cluster = c(CRP = "CRP_mg_L")`. This matches the names without
converting units. For ordered factors scored by rank, the fitted model
matches the level names to training ranks.

## Handling missing variables

A measurement may be missing for one participant or absent from the
entire cohort. The function uses the available measurements without
imputing the missing values. For a six-variable model, the default
`min_observed = 0.5` requires at least three measurements. Setting
`min_observed = 1` requires all six.

Participants with too few measurements stay in the output with no
assignment. Infinite values and NaN also prevent assignment. If no model
variables are present, check the column names before projecting.

For incomplete data, check `ProjectionFit$missingness$patterns` and
[`Cluster_PlotMaskRecovery()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotMaskRecovery.md).
A participant can have enough measurements for assignment even when
those measurements recover the cluster poorly. Check
`Flag_UnreliableCluster` in `DataWithClusters`.

## How participants are assigned

- K-means uses the nearest training center. Hierarchical clustering and
  PAM use the nearest medoid, a representative training profile.

- Mixture and latent class models use the fitted class probabilities.

- PCA and MCA models first calculate component scores. Missing variables
  can make these scores less reliable.

- A self-organizing map (SOM) finds the closest node on the training map
  and uses the assignment rule selected during training.

- HDBSCAN uses the nearest training core and can classify a participant
  as noise (cluster 0).

## Evaluating the assignments

Start with `DataWithClusters`. A participant may be close to two
clusters or far from every cluster. The first raises a question about
membership. The second raises a question about how well the model
represents that participant. A small `NoveltyP` indicates an unusual
profile relative to the training reference. It is not the probability of
belonging to a cluster.

## Comparing cohorts

Review `ProjectionFit$summary` and the available plots in
`ProjectionFit$plots`. In the novelty histogram, values near zero
indicate participants with unusually large distances. For SOM models,
check `ProjectionFit$cohort_shift` for differences in distance and node
occupancy. Interpret cohort summaries cautiously when projecting very
few participants.

## See also

[`Cluster_CreateShareableModel()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CreateShareableModel.md),
[`Cluster_PrepareMask()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PrepareMask.md),
[`Cluster_PlotMaskRecovery()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotMaskRecovery.md),
[`Cluster_ExportProbabilities()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_ExportProbabilities.md)
