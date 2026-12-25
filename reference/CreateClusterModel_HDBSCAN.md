# Fit a projectable HDBSCAN model

Use HDBSCAN to identify dense groups of participants and flag
observations outside those groups as noise.

## Usage

``` r
CreateClusterModel_HDBSCAN(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  minPts_range = 2:10,
  cluster_selection_epsilon_range = c(0, 0.05, 0.1),
  final_minPts = NULL,
  final_cluster_selection_epsilon = NULL,
  ZScoreType = NULL,
  Scaling = NULL,
  ClusterVariableName = "Cluster",
  seed = 23492L,
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  minPts = NULL,
  epsilon = NULL,
  crossfit_folds = 5L
)
```

## Arguments

- data:

  Data frame containing numeric clustering variables.

- variables:

  Variables used for clustering.

- method:

  Either `"exploratory"` or `"finalize"`.

- minPts_range:

  Candidate minimum-points settings in exploratory mode.

- cluster_selection_epsilon_range:

  Candidate extraction epsilon values.

- final_minPts, final_cluster_selection_epsilon:

  Finalized density settings.

- ZScoreType:

  Frozen numeric preprocessing. `Scaling` is a compatibility alias.

- Scaling:

  Compatibility alias for `ZScoreType`.

- ClusterVariableName:

  Output cluster column name.

- seed:

  Root random seed; stability uses seed + 1. Random seed retained for
  reproducibility.

- stability_resamples:

  Number of 90% participant subsample refits used to estimate candidate
  reproducibility. Subsamples are drawn without replacement. Use `0` to
  disable stability analysis.

- stability_progress:

  Whether to print subsample progress messages.

- stability_cores:

  Number of workers for stability refits. `NULL` uses a conservative
  CPU/memory cap: the smaller of 50% physical RAM and 75% of available
  RAM. Explicit values warn when their estimated memory exceeds this
  budget.

- minPts:

  Selected density minPts for finalize; do not also supply final_minPts.

- epsilon:

  Selected density epsilon for finalize; do not also supply
  final_cluster_selection_epsilon.

- crossfit_folds:

  Balanced held-out novelty folds (default 5L). Only the selected
  returned model is calibrated; each fold refits the finalized
  specification and preprocessing without re-selection. Candidate,
  stability and benchmark refits do not recursively calibrate.

## Value

A fitted HDBSCAN model with cluster/noise assignments, membership
probabilities, outlier scores, frozen nearest-core support thresholds,
and subsample ARI/Jaccard and noise-recovery metrics. Persistence is
higher-is-better, noise proportion is lower-is-better, and the extracted
class count is data-derived; membership probability and outlier score
are assignment diagnostics rather than candidate fit metrics. Figures
sit beside what they describe: `fit_plot` reviews the density grid;
`ModelInfo$plots` holds `density_review`, `persistence`,
`cluster_persistence`, and `profiles`; `ModelInfo$FitDiagnostics$plots`
holds the nearest-core-distance histogram and
`outlier_score_by_cluster`, both measured against the same frozen
reference a projected case is triaged on; `ModelFit$plots` holds
membership-probability figures; and `Stability$plots` holds subsample
agreement, per-cluster recovery, and noise recovery.

## Data requirements

Name ordered factors explicitly in `variables` to include them. The
model uses their level ranks and applies the same ranks to new
participants.

Use one row per participant and one numeric column per measurement.
Standardize measurements recorded in different units.

## Choosing the number of clusters

HDBSCAN determines the number of clusters. Use `method = "exploratory"`
to compare `minPts_range` and `cluster_selection_epsilon_range`. With
`method = "finalize"`, specify `final_minPts` and
`final_cluster_selection_epsilon`.

## Evaluating cluster quality

Compare cluster sizes, the proportion assigned to noise and stability
across settings. Use `stability_resamples` to assess how often the
groups recur in subsamples.

## Assigning new participants

Pass the fitted model and the new data to
[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md).
Use the nearest training core point and the fitted distance rule. A
participant can remain unassigned.

## Limitations

Projection approximates the density-based fit. A cluster specific to the
new cohort cannot be discovered by projection.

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

## Native output scheme

`DataWithClusters` retains the input rows in order. The `Cluster` column
contains integer assignments. HDBSCAN uses 0 for noise. MCA can retain
missing categories during training.
[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md)
uses available measurements when the minimum coverage requirement is
met. Probabilistic workflows (Mclust, PCA + Mclust, MCA + Mclust and
latent class) provide MembershipProbability (largest assigned-class
posterior), Prob_1, Prob_2, etc. (person-level class posteriors),
Entropy (normalized to 0-1), Margin (largest minus second-largest
posterior), Flag_BoundaryParticipant (Margin below
boundary_margin_threshold OR Entropy above boundary_entropy_threshold)
and BoundaryReason (low_margin, high_entropy, both, or NA for a
non-boundary or unmapped person). Threshold defaults are 0.2 and 0.6,
stored in Specification\$projection and frozen for projection. The
boundary flag determines Membership, after distance/group precedence in
FitClass. Redundant Uncertainty is removed from person tables; a
non-redundant value is retained as ClassificationUncertainty. User
inputs in hard workflows are retained rather than being mistaken for
probability diagnostics. Latent-class fit diagnostics still measure 1 -
MembershipProbability internally. Hard pipelines (k-means, PCA +
k-means, Gower + PAM, hierarchical and HDBSCAN) have no class-posterior,
entropy, margin or boundary columns. HDBSCAN's DensityMembershipStrength
is its training density-support strength, not a posterior probability.
AssignmentMargin in hard pipelines is a distance difference, not a
probability margin.

Native models now calibrate one selected returned specification by
balanced cross-fitting (crossfit_folds = 5L) in exploratory and finalize
modes. NoveltyP ranks held-out scores; projected scores use the full
fitted model. Training ranks exclude self (resolution 1/n_ref);
projections use (1 + count(reference \>= score))/(n_ref+1). Ties are
conservative. This is approximate held-out calibration, not an exact
guarantee for a refitted full model. Score definitions are unchanged:
mixture negative log density, latent-class negative log marginal
likelihood, centroid/medoid/core distance, plus the
training-standardized reconstruction term for PCA/MCA when available.
Fold normalization uses fold-training rows only. The full normalization
is frozen for projection. MCA's new scorer can use fitted missing
modalities; NoveltyP_InSample keeps its original complete-input
handling.

DistanceFit is Typical above unusual_alpha = 0.01, Unusual down to
outlier_alpha = 0.001, then Outlier. Thresholds below finite-reference
resolution use the minimum NoveltyP tail with a message and an explicit
rule in Specification. Membership follows Flag_BoundaryParticipant in
probabilistic methods; hard methods use Not assessed. Combined FitClass
priority is Not mapped, candidate-group member (unused natively),
Outlier, Unusual profile, Uncertain membership, Good fit. Native
posterior/distance candidate heuristics and percentile outlier policies
have been removed. Cluster assignments, probabilities, entropy, margin
and boundary flags are unchanged.

ModelInfo\_\* ProjectionReference stores row-aligned crossfit scores and
frozen full-model score normalization. Specification stores fold
settings, seeds and covariance fallback deviations. Gaussian folds try
VVV -\> EEE -\> EEI, or VVI -\> EEI, at the same k. Terminal fit/scoring
failure errors; no folds are silently dropped. All-noise HDBSCAN final
models cannot calibrate without usable cores. Saved native models
lacking the reference require a refit. The user's seed remains in
Specification\$seed; seed_crossfit is derived as seed + 2 modulo the
largest R integer and stored under Specification\$seeds. The added
calibration phase restores the caller's random stream.

## References

[`dbscan::hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.html)
identifies clusters and noise points.

Hahsler M, Piekenbrock M, Doran D (2019). dbscan: Fast Density-Based
Clustering with R. Journal of Statistical Software, 91(1), 1-30.
[doi:10.18637/jss.v091.i01](https://doi.org/10.18637/jss.v091.i01)

McInnes L, Healy J, Astels S. hdbscan: Hierarchical density based
clustering. *J Open Source Softw.* 2017;2(11):205.

## See also

[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md),
[`Cluster_CompareModels()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareModels.md),
[`Cluster_CompareMethodStability()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareMethodStability.md)
