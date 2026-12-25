# Fit covariance-aware K-means clusters on a frozen SOM

Fit a self-organizing map (SOM), then group its nodes using K-means on
the transformed node profiles.

## Usage

``` r
CreateClusterModel_SOM_KMeans(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  final_k = NULL,
  nstart = 50L,
  covariance_shrinkage = 0.05,
  ClusterVariableName = "Cluster",
  seed = 23492L,
  som_xdim = NULL,
  som_ydim = NULL,
  map_from = NULL,
  grid_screen_args = list(),
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  ...
)
```

## Arguments

- data:

  Data frame containing numeric clustering variables.

- variables:

  Character vector of clustering variables.

- method:

  Either `"exploratory"` or `"finalize"`.

- k_range:

  Candidate cluster counts in exploratory mode.

- final_k:

  Explicit cluster count in finalize mode.

- nstart:

  Number of K-means random starts; defaults to 50.

- covariance_shrinkage:

  Number from zero to one, default 0.05. Covariance is shrunk toward a
  spherical matrix with the same average variance. Zero requires
  positive-definite node covariance.

- ClusterVariableName:

  Name of the appended cluster column.

- seed:

  Root seed, default 23492L. Derived seeds preserve the previous SOM
  (934521), node-clustering (93421) and cross-fit (934523) streams. The
  derived stability seed defaults to 934522; all seeds are stored in
  Specification.

- som_xdim, som_ydim:

  Optional integers for SOM grid dimensions. If NULL (and no
  `map_from`), the grid is chosen from the map alone by
  [`SOM_ScreenGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_ScreenGrid.md)
  before any mixture is fitted, so no value of k and no covariance model
  influences it: a floor of 3 nodes per clustering variable and a
  ceiling from sparse nodes, measurement noise and the node cap. The
  nominal 30-nodes-per-variable cap is raised to include the target;
  only an explicit max_nodes can reduce it below the target. The 5 \*
  sqrt(n) target is moved into that range. The screen is returned in
  `ModelInfo_SOM$grid_screen`; review it with
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and override
  the choice by supplying both dimensions. Explicit dimensions are never
  resized; a warning is given when they fall below the
  3-nodes-per-variable floor.

- map_from:

  Optional exploratory `Pipeline_SOM_MClust` object. In a finalized fit,
  reuse only its resolved dimensions, topology, neighbourhood, and SOM
  seed. Clustering-variable names and order must match. Training
  preprocessing is deliberately recomputed on `data`; pass
  `ZScoreType = "ZScoreObj"` to reuse scaling explicitly.

- grid_screen_args:

  Named automatic-screen overrides: sides = NULL; refits = NULL (5, or 3
  above 5000 complete people); jitter_sd = 0.25; reliability = NULL;
  noise_sd = NULL (measurement noise defaults to 0.25 independently of
  jitter; reliability gives sqrt(1 - reliability));
  min_nodes_per_variable = 3; max_nodes_per_variable = 30; max_nodes =
  NULL; max_one_person_prop = 0.10; max_empty_prop = 0.05; low_density_n
  = 3L; pair_sample = 20000L; trust_sample = 1000L; trust_k = 10L;
  select = "target"; progress = FALSE; cores = 1L (inherits
  stability_cores when supplied). Seed, topology, neighbourhood and
  epochs come from the model. Ignored with explicit dimensions or
  map_from.

- stability_resamples:

  Number of full-pipeline 90% participant subsample refits.

- stability_progress:

  Whether to print stability progress.

- stability_cores:

  Worker count, or `NULL` for the shared memory-aware policy.

- ...:

  SOM preprocessing and map controls passed to
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md),
  including `ZScoreType`, `som_xdim`, `som_ydim`, `som_epochs`, and
  `Relabel`. Assignment is hard and node weighting is uniform; mixture
  and stability controls in `...` are rejected. Unknown forwarded
  argument names error.

## Value

A `Pipeline_SOM_KMeans` object with `ModelInfo`, `ModelInfo_KMeans`,
`ModelInfo_SOM`, `fit_plot`, `Specification`, and `Stability`. Finalized
models include `DataWithClusters` and `ModelFit`. `ModelInfo$Whitening`
freezes the node mean, raw and regularized covariance, and transforms.
`ModelInfo$fit_table` reports whitened-node WSS, silhouette,
Calinski-Harabasz, minimum node and participant counts, and size
balance. `ModelInfo$centers` and profile figures use original SOM
feature units; `kmeans_model$centers` uses whitened coordinates.
`cluster_sizes` reports node and participant counts, including empty
nodes.

## Details

Participants inherit their frozen best-matching node's cluster.
`DistanceToCentroid` measures participant distance to that cluster's
centroid in the frozen Mahalanobis metric. `AssignmentMargin` is
distance to the closest alternative centroid minus assigned-centroid
distance; it can be negative. `Flag_ProjectionDisagreement` compares
inherited assignment to nearest-centroid assignment without changing the
label. `Node*` fields describe the corresponding node profile. These
measures are not membership probabilities. SOM distance diagnostics
remain in `ModelInfo_SOM$SOMFit`; centroid diagnostics are in
`ModelInfo$FitDiagnostics`. Stability retrains scaling, the SOM,
whitening, and K-means on participant subsamples with reference grid
dimensions. It accompanies the initial recommendation without changing
node labels after map assembly. External preprocessing supplied by the
caller remains externally fixed during refits.

## Data requirements

Name ordered factors explicitly in `variables` to include them. The
model uses their level ranks and applies the same ranks to new
participants.

Use one row per participant and numeric columns on comparable scales.
Check the number of complete rows available to train the map.

## Choosing the number of clusters

Use `method = "exploratory"` to compare cluster counts in `k_range`. Use
`method = "finalize"` with `final_k` to fit the selected solution.

## Evaluating cluster quality

Compare the number of participants and nodes per group. Review the group
profiles and stability. Use `stability_resamples` to assess how often
the groups recur in subsamples.

## Assigning new participants

Pass the fitted model and the new data to
[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md).
Find each participant’s best-matching node on the training map and use
its saved cluster assignment.

## Limitations

Each node has equal weight in K-means, even when participant counts
differ.

## Stability output

Stability assesses internal reproducibility by full-pipeline 90%
participant subsampling without replacement. For each replicate, 90% of
complete participants are selected once, all preprocessing, any
reduction (PCA, MCA, or SOM), and the selected clustering method are
refit. Most pipelines compare assignments for sampled participants.
SOM + Mclust instead maps the complete reference cohort onto every refit
and compares the resulting full participant partition.
`Specification$stability$comparison_scope` records the policy used. It
is an internal sensitivity analysis, not independent-cohort validation.

`Specification$stability` records the analysis provenance:

- `resamples`: requested number of 90% subsample refits.

- `seed`: seed used to derive reproducible sampling and model seeds.

- `refit_scope`: whether agreement is calculated directly in the
  refitted sample or after refit projection onto the reference cohort.

- `comparison_scope`: the participants entering replicate agreement
  metrics; most pipelines use `"sampled_participants"`, while SOM +
  Mclust uses `"all_reference_participants"`.

- `resample_type`: `"subsample_without_replacement"` for the primary
  stability analysis.

- `resample_fraction`: the retained participant fraction, `0.90`.

- `resample_fractions`: every requested retention fraction. The default
  is `0.90`; additional values create an opt-in deletion-stability curve
  without replacing the 90% primary screen.

- `coassignment_limit`: maximum number of complete training participants
  (2,000) for which the full pairwise co-assignment matrix is
  calculated.

- `noise_policy`: whether the method has noise labels. For ordinary
  methods it is `"all clusters included"`; HDBSCAN variants retain noise
  in ARI but exclude it from phenotype-level Jaccard recovery.

- `requested_cores`, `resolved_cores`, and `worker_policy`: the
  requested and resolved refit workers and the reason for the
  resolution. Automatic resolution is capped by CPU, refit count, and
  the smaller of 50% physical RAM and 75% currently available RAM.
  Pairwise-memory methods are run serially automatically.

- `estimated_bytes_per_worker`, `estimated_total_bytes`,
  `physical_memory_bytes`, `available_memory_bytes`, and
  `safe_memory_budget_bytes`: the conservative memory audit used to
  resolve automatic workers. An explicit worker request is preserved
  (within the CPU/scheduler cap) but warns if it exceeds the estimated
  safe budget.

`Stability$replicates` has one row per requested refit. `Model` and
`Classes` identify the selected candidate (for HDBSCAN, `Classes` is the
data-derived extracted count); `Replicate` is its sequence number;
`Status` is `"success"` or a failure status; `SamplingSeed` and
`ModelSeed` identify the participant draw and refit initialization
policy; and `Error` contains the error message for an unsuccessful
refit. `ARI` is the primary successful-refit metric: it is invariant to
cluster numbering, higher is better, and it can be negative when
agreement is worse than chance.

`Stability$cluster_recovery` has one row for each reference `Cluster` in
each successful `Replicate`. `Jaccard` is the recovery of that reference
cluster after matching it to the subsample cluster with the largest
Jaccard overlap; higher is better and one is exact recovery. `Model` and
`Classes` again identify the fitted candidate.

`Stability$summary` combines successful subsample refits:
`StabilitySuccessRate` is successful refits divided by requested refits,
an operational reliability measure that does not enter the
reproducibility score. `StabilityARI_Mean` and `StabilityARI_P05` are
the mean and fifth percentile of ARI. `StabilityJaccard_Mean` and
`StabilityJaccard_Min` are respectively the mean cluster-level recovery
and the minimum of the cluster-specific mean recoveries across
replicates. `ReproducibilityScore` does not include success rate. For
most pipelines it is the mean of finite `StabilityARI_Mean` and
`StabilityJaccard_Mean` values; SOM + Mclust uses `StabilityARI_Mean`
directly because it selects on agreement of the final participant
partition.

SOM + Mclust additionally returns `StabilityARI_NonBoundary`,
`StabilityARI_NonBoundary_P05`, and non-boundary Jaccard summaries.
These are secondary diagnostics calculated only on the fixed
reference-model mask with `SoftMargin` below its threshold or
`SoftEntropy` above its threshold excluded. The primary all-participant
ARI always retains these boundary participants. `boundary_summary`
reports their count and proportion overall and within each reference
cluster. Earlier posterior-based `Core` fields are retained for
compatibility as descriptive diagnostics; they are not the
boundary-aware sensitivity measure.

`Stability$failures` repeats the replicate columns for unsuccessful
refits, making fit failures auditable without mixing them with
successful metrics.

`Stability$participant_inclusion` is one row per complete reference
participant. `.row_id` identifies the merge-safe input row, `Cluster`
its reference assignment, `SuccessfulRefits` the number of usable
refits, and `InclusionProbability` the proportion of those refits in
which the participant returned to that cluster's label-matched subsample
cluster. `Model` and `Classes` identify the candidate. Higher inclusion
is better.

`Stability$cluster_inclusion` summarizes inclusion within each reference
`Cluster`: `MeanInclusion`, `P05Inclusion`, and `MinInclusion` are the
mean, fifth percentile, and minimum participant inclusion probabilities;
`Model` and `Classes` identify the candidate. Higher values indicate
that all, not only the average, of a cluster is recovered consistently.

`Stability$coassignment` is available only when the complete training
cohort has at most `coassignment_limit` participants. Each candidate
entry has a `status` of `"available"`, `"skipped"`, or
`"not_available"`; `reason` explains a non-available result; `matrix` is
the pairwise probability that two complete reference participants are
assigned together across successful subsample refits; and `.row_id` maps
matrix rows and columns to the same identifiers returned in
`DataWithClusters` and `DataWithClusters`. Higher matrix values mean
more consistent pairwise co-membership. Where more than one candidate is
summarized, entries are named by its `Model_Classes` key. The matrix is
diagnostic only and is never used for selection.

SOM + Mclust additionally returns memory-safe final-partition
diagnostics for every cohort size. `co_membership_by_cluster` reports
the proportion of within-reference-cluster participant pairs retained
together (`Cohesion`) and the probability of co-assignment with
outsiders (`CrossMixing`). `co_membership_between_clusters` reports
cross-reference-cluster co-assignment probabilities.
`split_merge_reference` and `split_merge_refit` identify dominant
sources, shares, and effective numbers of groups, while
`profile_recovery` reports matched-cluster correlation and RMSE for mean
clustering-variable profiles on the frozen reference scale. These
explain the nature of membership changes; they do not supersede ARI.

`deletion_curve` summarizes ARI, VI, NMI, and Fowlkes–Mallows agreement
at each requested participant-retention fraction. It is useful for
describing sensitivity to increasing cohort perturbation, not for
selecting the least demanding fraction.

`Stability$plots` contains `cluster_recovery` (per-cluster Jaccard),
`partition_metrics` (the ARI distribution), and `cluster_inclusion`; it
also contains a co-assignment heatmap when the matrix is available.
These diagnostics complement rather than replace ARI and Jaccard: none
can turn a poorly reproducible cluster into a stable phenotype.

Metric sources: Hubert and Arabie (1985) define ARI; Jaccard (1901)
defines the overlap coefficient; and Monti et al. (2003) describe
resampling-based consensus co-assignment.

## References

The model uses
[`kohonen::supersom()`](https://rdrr.io/pkg/kohonen/man/supersom.html)
for the map and [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html)
for clustering. Silhouette widths use
[`cluster::silhouette()`](https://rdrr.io/pkg/cluster/man/silhouette.html).

Wehrens R, Kruisselbrink J (2018). Flexible Self-Organizing Maps in
kohonen 3.0. Journal of Statistical Software, 87(7), 1-18.
[doi:10.18637/jss.v087.i07](https://doi.org/10.18637/jss.v087.i07)

R Core Team (2026). R: A Language and Environment for Statistical
Computing. R Foundation for Statistical Computing, Vienna, Austria.

Maechler M, Rousseeuw P, Struyf A, Hubert M, Hornik K (2026). cluster:
Cluster Analysis Basics and Extensions. R package version 2.1.8.2.
[doi:10.32614/CRAN.package.cluster](https://doi.org/10.32614/CRAN.package.cluster)

## See also

[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md),
[`Cluster_CompareModels()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareModels.md),
[`Cluster_CompareMethodStability()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareMethodStability.md)
