# Fit HDBSCAN clusters on a frozen self-organizing map

Fit a self-organizing map (SOM), then group its nodes using HDBSCAN on
the node profiles.

## Usage

``` r
CreateClusterModel_SOM_HDBSCAN(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  minPts_range = 2:10,
  cluster_selection_epsilon_range = c(0, 0.05, 0.1),
  final_minPts = NULL,
  final_cluster_selection_epsilon = NULL,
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

  Data frame used to train the SOM and node-level HDBSCAN model.

- variables:

  Numeric variables used for SOM training.

- method:

  Either `"exploratory"` or `"finalize"`.

- minPts_range:

  Candidate HDBSCAN minimum-point settings for SOM nodes.

- cluster_selection_epsilon_range:

  Candidate HDBSCAN extraction epsilon settings.

- final_minPts:

  Optional finalized HDBSCAN minimum-point setting.

- final_cluster_selection_epsilon:

  Optional finalized extraction epsilon.

- ClusterVariableName:

  Name of the appended cluster column.

- seed:

  Root seed, default 23492L. Derived seeds preserve the previous SOM
  (934521), node-clustering (93421) and cross-fit (934523) streams. The
  derived stability seed defaults to 93422; all seeds are stored in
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

  Number of 90% participant subsample refits used for the selected
  model's stability in either mode. Subsamples are drawn without
  replacement and reuse the reference model's resolved SOM grid
  dimensions.

- stability_progress:

  Whether to print subsample progress messages.

- stability_cores:

  Number of workers for stability refits. `NULL` uses a conservative
  CPU/memory cap: the smaller of 50% physical RAM and 75% of available
  RAM. Explicit values warn when their estimated memory exceeds this
  budget.

- ...:

  SOM map and preprocessing controls passed to
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md).
  Unknown names error. Assignment is always hard and node weighting
  uniform; neither can be overridden.

## Value

A `Pipeline_SOM_HDBSCAN` object containing frozen SOM and HDBSCAN node
models, assignments, diagnostics, and a projection specification.
Persistence and minimum node-cluster size are higher-is-better, noise
proportion is lower-is-better, and extracted class count is
data-derived. Mapped people inherit integer node labels, including noise
as Cluster 0; only incomplete people have NA clusters.
fit_table\$Classes and fit_table\$NoiseProportion describe nodes.
ParticipantClasses and ParticipantNoiseProportion describe the mapped
training people under each candidate. These additional diagnostics do
not change candidate ranking. Specification\$selected records minPts and
lowercase epsilon, matching
[`CreateClusterModel_HDBSCAN()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_HDBSCAN.md).

## Data requirements

Name ordered factors explicitly in `variables` to include them. The
model uses their level ranks and applies the same ranks to new
participants.

Use one row per participant and numeric columns on comparable scales.
Check the number of complete rows available to train the map.

## Choosing the number of clusters

HDBSCAN determines the number of clusters. Use `method = "exploratory"`
to compare `minPts_range` and `cluster_selection_epsilon_range`. With
`method = "finalize"`, specify `final_minPts` and
`final_cluster_selection_epsilon`.

## Evaluating cluster quality

Check how many nodes and participants are classified as noise. Compare
the size and stability of the remaining groups. Use
`stability_resamples` to assess how often the groups recur in
subsamples.

## Assigning new participants

Pass the fitted model and the new data to
[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md).
Find each participant’s best-matching node on the training map and use
its saved cluster or noise label.

## Limitations

Density is measured across nodes. A densely populated node can still be
classified as noise.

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
for the map and
[`dbscan::hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.html)
for clustering.

Wehrens R, Kruisselbrink J (2018). Flexible Self-Organizing Maps in
kohonen 3.0. Journal of Statistical Software, 87(7), 1-18.
[doi:10.18637/jss.v087.i07](https://doi.org/10.18637/jss.v087.i07)

Hahsler M, Piekenbrock M, Doran D (2019). dbscan: Fast Density-Based
Clustering with R. Journal of Statistical Software, 91(1), 1-30.
[doi:10.18637/jss.v091.i01](https://doi.org/10.18637/jss.v091.i01)

## See also

[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md),
[`Cluster_CompareModels()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareModels.md),
[`Cluster_CompareMethodStability()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareMethodStability.md)
