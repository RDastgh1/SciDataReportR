# Cluster self-organizing map nodes using Gaussian mixtures

Fit a self-organizing map (SOM), then group its nodes using a Gaussian
mixture model on the node profiles.

## Usage

``` r
CreateClusterModel_SOM_MClust(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  models = c(1, 2, 3, 6),
  final_k = NULL,
  final_model = NULL,
  ClusterVariableName = "Cluster",
  ZScoreType = c("Center and Scale", "Center Only", "Scale Only", "ZScoreObj",
    "PreZScored"),
  ZScoreObject = NULL,
  som_xdim = NULL,
  som_ydim = NULL,
  map_from = NULL,
  grid_screen_args = list(),
  som_topo = "hexagonal",
  som_neigh = "gaussian",
  som_epochs = 100L,
  node_weighting = c("uniform", "occupancy"),
  assignment = c("soft", "hard"),
  soft_n_nodes = 3L,
  soft_kernel = c("inverse", "gaussian"),
  soft_bandwidth = NULL,
  boundary_margin_threshold = 0.2,
  boundary_entropy_threshold = 0.6,
  cluster_order = c("model", "size"),
  Relabel = TRUE,
  ZScorePrefix = "Z_",
  ZScoreVars = NULL,
  id_var = NULL,
  model_min_nodes_per_cluster = NULL,
  model_min_nodes_per_variable = 3,
  mixture_min_node_people = 0L,
  min_cluster_prop = 0.05,
  criteria_weights = NULL,
  crossfit_folds = 5L,
  stability_resamples = 0L,
  stability_type = c("subsample", "seed"),
  stability_candidates = c("all", "best_per_k"),
  stability_top_n = NULL,
  stability_fractions = 0.9,
  stability_progress = FALSE,
  stability_cores = NULL,
  seed = 23492L,
  mixture_control = list(),
  structure_control = list()
)
```

## Arguments

- data:

  Data frame containing the variables to be used in SOM and clustering.

- variables:

  Optional character vector of variable names. If NULL, numeric
  variables are auto-detected using
  `SciDataReportR::GetNumVars(df, Ordinal = FALSE)`. In
  `ZScoreType = "PreZScored"`, this can also be NULL if you supply
  `ZScoreVars` or if Z-score columns can be auto-detected by prefix.

- method:

  One of `"exploratory"` (default) or `"finalize"`. In `"exploratory"`,
  a grid of models is fit and AHP chooses the recommended solution. In
  `"finalize"`, the user must specify `final_k` and `final_model`.

- k_range:

  Integer vector of numbers of clusters/profiles to consider in
  exploratory mode. Default `2:10`.

- models:

  Case-insensitive Mclust names (EEI, VVI, EEE, VVV) or IDs. Integer
  vector of model specifications for tidyLPA's mclust backend. Model 1
  uses equal variance and zero covariance; model 2 uses varying variance
  and zero covariance; model 3 uses equal variance and equal covariance;
  and model 6 uses varying variance and varying covariance.
  Zero-covariance models assume conditional independence between
  variables within each cluster. Equal parameters are shared across
  clusters; varying parameters are cluster-specific. Supported values
  and the default are `c(1, 2, 3, 6)`. Models 4 and 5 require OpenMx and
  are intentionally unsupported.

- final_k:

  Integer; number of profiles for `method = "finalize"`.

- final_model:

  Case-insensitive Mclust name or integer ID. Integer; model
  specification for `method = "finalize"` (should be one of `models`).

- ClusterVariableName:

  Name of the cluster column in the output. Defaults to `"Cluster"`. If
  this column already exists in `df`, it is overwritten (with a
  message).

- ZScoreType:

  One of:

  - `"Center and Scale"` (default)

  - `"Center Only"`

  - `"Scale Only"`

  - `"ZScoreObj"` (use an existing ZScore object)

  - `"PreZScored"` (use existing Z-score columns in df as-is)

- ZScoreObject:

  Optional ZScoreObj (from
  [`ZScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_CreateObject.md)
  or
  [`ZScore_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_Project.md))
  to use when `ZScoreType = "ZScoreObj"`.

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

- som_topo:

  SOM topology for
  [`kohonen::somgrid()`](https://rdrr.io/pkg/kohonen/man/unit.distances.html),
  default `"hexagonal"`.

- som_neigh:

  SOM neighbourhood function, default `"gaussian"`.

- som_epochs:

  Positive integer batch SOM training epochs, also used for grid
  screening and stability refits. Default 100.

- node_weighting:

  Whether SOM nodes enter the mixture with equal map-space weight
  (`"uniform"`, default) or their training participant occupancy
  (`"occupancy"`). Occupancy weighting supports Models 1–3 only.

- assignment:

  Participant phenotype definition: `"hard"` maps the Mclust class of
  the best-matching SOM node; `"soft"` sums the Mclust node posterior
  probabilities across nearby SOM nodes and chooses the largest
  participant-level probability. Both outputs are always retained; the
  default `"soft"` controls the canonical `Cluster`.

- soft_n_nodes:

  Number of nearest SOM nodes used by soft projection. Their
  inverse-squared standardized-feature distances are normalized to
  proximity weights. Default `3`.

- soft_kernel:

  Soft assignment kernel: inverse squared distance (default) or
  Gaussian. Inverse is fuzzy k-nearest neighbours over prototypes with
  fuzzifier 2 (Keller, Gray and Givens, 1985).

- soft_bandwidth:

  Positive Gaussian bandwidth. NULL uses the median training distance to
  the closest node, with 1 used for a zero median. The resolved
  bandwidth is stored in Specification\$projection and reused by
  projection; refits resolve their own bandwidth.

- boundary_margin_threshold:

  Minimum difference between the largest and second-largest soft class
  probabilities before a participant is flagged as a boundary
  participant. Default `0.20`.

- boundary_entropy_threshold:

  Maximum normalized soft-membership entropy before a participant is
  flagged as a boundary participant. Default `0.60`. A flag is set if
  either boundary criterion is met.

- cluster_order:

  How finalized clusters are numbered: `"model"` (default) keeps the
  mixture's own order, which matches earlier versions; `"size"`
  renumbers them largest first (by map nodes) so numbering does not
  depend on the mixture's arbitrary component order. Mixture parameters
  in `ModelInfo_MClust` keep the mixture's order;
  `ModelInfo_MClust$cluster_order` maps one to the other.

- Relabel:

  Logical; if TRUE (default), aweSOM plots are relabeled using variable
  labels from the *original* `df` (via Hmisc or sjlabelled when
  available) by stripping the Z-score prefix.

- ZScorePrefix:

  Character prefix used for Z-score columns when
  `ZScoreType = "PreZScored"`. Default `"Z_"`.

- ZScoreVars:

  Optional character vector of Z-score column names to use when
  `ZScoreType = "PreZScored"`. If NULL, the function attempts to infer
  them from `variables` or by detecting columns starting with
  `ZScorePrefix`.

- id_var:

  Optional character scalar. If provided and present in `df`, this
  column is carried into `DataWithClusters` for convenience.

- model_min_nodes_per_cluster:

  Optional warning threshold for average SOM nodes per requested
  cluster. NULL (default) disables this check.

- model_min_nodes_per_variable:

  Positive eligibility threshold in SOM nodes per clustering variable
  (default 3). A candidate is ineligible when the map has fewer than
  this many nodes per variable entering the mixture, or fewer nodes than
  free mixture parameters (over-parameterized).

- mixture_min_node_people:

  Minimum number of training participants a SOM node must hold to enter
  the node-level mixture fit. Default `0` fits every node. Use `1` to
  leave empty nodes out, so unoccupied map regions do not count as
  observations in AIC/BIC. Nodes left out are classified afterwards by
  the fitted mixture model, so every node still carries a phenotype and
  posterior probabilities for projection.

- min_cluster_prop:

  Smallest-cluster share used only for Flag_SmallCluster (default 0.05).
  It never affects eligibility, AHP or recommendation. Five percent can
  still represent many people in a large sample.

- criteria_weights:

  Composite selection weights. NULL gives equal weights over AIC, BIC
  and Entropy, adding Reproducibility when stability runs. Accepted
  criteria are AIC, BIC, Entropy, Reproducibility, Posterior and
  Boundary. Posterior and Boundary are opt-in; Boundary favors fewer
  boundary people. Supply a named non-negative vector with positive
  total, or a square positive reciprocal pairwise matrix with matching
  criterion row/column names. The matrix's principal eigenvector
  supplies AHP weights; Saaty's consistency ratio warns above 0.10.
  Reproducibility requires positive stability_resamples.

- crossfit_folds:

  Balanced distance-calibration folds (default 5). Must be an integer
  from 2 through the complete training count. Only the returned model is
  calibrated; candidate, grid-screen and stability fits are excluded.
  Each fold refits a map with the same grid size, topology and epochs on
  the remaining people, initialized from those rows only. Held-out
  distances calibrate NoveltyP, training novelty ranks and no-shift
  ranges; held-out residuals supply the variable-drift reference.
  Preprocessing is fitted once on full training data and held fixed
  within folds. Grid size is not selected again and mixtures are not
  refitted. NoveltyP is a cross-fitted empirical novelty p-value
  (conformal-style): projected people use the final full-data map,
  unlike held-out references. Split-conformal finite-sample validity is
  not guaranteed; calibration is empirical. See
  [`Cluster_PlotNoveltyCalibration()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotNoveltyCalibration.md).

- stability_resamples:

  Number of 90% participant subsample refits used to assess
  reproducibility for every successful exploratory candidate. Subsamples
  are drawn without replacement and reuse the reference model's resolved
  SOM grid dimensions and the reference SOM seed. Each refit maps the
  complete reference cohort before scoring participant assignments.
  Defaults to `0` (disabled); use `30` for an exploratory stability
  screen.

- stability_type:

  `subsample` (default), `seed`, or both. Seed refits retain every
  participant, vary SOM and mixture seeds from seed_stability, and keep
  the grid fixed. With both types, AHP reproducibility is the mean of
  their two mean ARIs (subsampling uses the primary retained fraction).
  Stability tables include StabilityType; cluster_recovery_summary holds
  per-cluster MeanJaccard by type. Only mean ARI is summarized.

- stability_candidates:

  Which candidates receive subsample stability: `"all"` (default) or
  `"best_per_k"`, the highest-ranked candidate (by the composite index
  without reproducibility, eligible first) at each number of profiles,
  so stability can inform the choice of k across the whole range.
  Candidates without stability keep `NA` reproducibility and are not
  recommended.

- stability_top_n:

  Optional integer. When supplied, stability is estimated only for the
  top `stability_top_n` candidates ranked by the composite index without
  reproducibility (eligible candidates first); the others keep `NA`
  stability and are not recommended. Use it to screen a large candidate
  grid, e.g. `stability_top_n = 5`.

- stability_fractions:

  Shares retained in subsample stability refits, drawn without
  replacement (default 0.90 retains 90% and leaves out 10%). Used only
  when stability_resamples \> 0 and subsample stability is requested;
  seed-only refits retain all complete people.

- stability_progress:

  Logical; if TRUE, print subsample progress messages.

- stability_cores:

  Number of workers for stability refits. `NULL` uses a conservative
  estimate based on CPU, refit count, and memory: the smaller of 50%
  physical RAM and 75% currently available RAM. Explicit values are
  retained up to the scheduler/CPU limit and warn if their estimated
  memory exceeds that budget. Each worker holds a refit in memory.

- seed:

  Integer root seed (default 23492L), saved only in Specification\$seed.
  Derived SOM, mixture, cross-fit and stability seeds are stored only in
  Specification\$seeds: seed, seed - 841100, seed + 2, and seed + 1,
  reduced modulo the largest R integer. map_from retains its saved SOM
  seed.

- mixture_control:

  Named list of engine overrides: mixture_progress = FALSE,
  mixture_em_itmax = 1000L, mixture_em_tol = 1e-05,
  mixture_weighted_starts = 10L, mixture_bootstrap_n = 0L,
  mixture_timeout_seconds = 120, mixture_drop_zero_sd = TRUE,
  mixture_zero_sd_tol = 1e-08, skip_model_after_n_failures = 2L,
  slow_fit_seconds = 120. Unknown or duplicate names error. NULL timeou
  disables it. mixture_weighted_starts is the number of seeded random
  starts for occupancy-weighted mixtures; the highest log-likelihood fit
  is kept. The resolved list is stored in
  Specification\$mixture_control.

- structure_control:

  List controlling the marker-structure reference stored at finalize for
  [`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md)'s
  structure test and
  [`Cluster_CompareStructure()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareStructure.md):
  `enabled` (default `TRUE`), `method` (`"spearman"`), `n_splits`
  (no-shift splits, 200), `probs` (0.95) and `seed`. Stored in
  `ModelInfo_SOM$ProjectionReference$structure`.

## Value

A list of class `"Pipeline_SOM_MClust"` with components:

- `method`, `vars_used`, `ZScoreType`, `ZScoreObject`, `ZScoreVars`,
  `ClusterVariableName`

- `DataWithClusters`: original `df` with canonical cluster, hard/soft
  assignment, soft membership, and boundary diagnostic columns appended

- `DataWithClusters$SOM_Distance_CrossFit`: held-out Euclidean distances
  from independent fold maps. Incomplete rows remain NA.
  `SOM_Distance_Training` retains in-sample distances.
  ProjectionReference\$selected_reference identifies the training
  default. ProjectionReference\$crossfit contains folds and seed
  (calibration controls), distances (.row_id, fold,
  SOM_Distance_CrossFit), residuals (.row_id and Resid\_\* columns),
  variable_contribution (including median_sq_residual, the median
  squared residual per variable), and no_shift_benchmark (Fold, N,
  ReferenceN, DistanceShift, DistanceDistribution): descriptive
  fold-versus-remainder diagnostics only, not no-shift ranges.
  Projection computes size-matched bootstrap ranges without map-training
  uncertainty.

- `ModelFit$boundary_summary`: BoundaryReason, N and Share among
  complete participants. `ModelFit$boundary_threshold_grid` gives
  Margin, Entropy and BoundaryPct for 15 threshold combinations.
  BoundaryPct is a 0-1 share, displayed as percent only. The original 15
  rows and order are preserved; an absent model-threshold pair is
  appended once. Defaults 0.20 / 0.60 are review conventions, not
  estimates.

- `ModelInfo_SOM$diagnostics`: map_quality (one-row tibble of
  quantization error, variance captured, topographic error and sparse
  node counts/shares), u_matrix (NodeID and U), and border_alignment
  (border/interior mean U, difference and one-sided 999-permutation
  p-value, conditional on permutations with both border and interior
  nodes; ValidPermutations reports that count).

- `ModelInfo_MClust$ahp_sensitivity`: weight schemes, normalized
  weights, top candidate and rank of the current recommendation.
  `BoundaryPct` in the fit table is the share of complete boundary
  participants (0–1).

- `fit_plot`: the candidate review drawn by
  [`Cluster_PlotFitReview()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotFitReview.md):
  AIC, BIC, entropy and boundary % against k by model family, plus mean
  ARI across refits when stability is run and the BLRT p-value when
  bootstraps are requested. The recommendation remains in the table and
  ineligible candidates are marked.

- `ModelInfo_SOM`: list with `som_model`, `som_codes`, `som_grid`,
  `som_grid_info`, `grid_screen` (the
  [`SOM_ScreenGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_ScreenGrid.md)
  result when the grid was chosen automatically, otherwise NULL),
  `training_variable_summary`, `SOMFit` (distance diagnostics,
  baselines, and per-cluster flags), `plots` (aweSOM plots)

- `ModelInfo_MClust`: list with `mixture_models`, `fit_table`, `AHP`
  information, and `diagnostics` for LPA warnings, failures, runtimes,
  and preprocessing

- `Stability`: subsample replicate, cluster recovery, and summary tables
  when `stability_resamples > 0`

- `ModelFit`: list with `node` (one row per SOM node: its prototype,
  Mclust posterior probabilities `NodeProb_*`, `Cluster`, `NodeN`
  training participants, and `Flag_BorderNode`, TRUE when a neighbouring
  node on the map belongs to another cluster), and probability plots.
  Person-level mapping and probabilities are in DataWithClusters.
  [`SOM_PlotMap()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_PlotMap.md)
  draws the node table on the map.

## Details

Missing data

- SOM and clustering are fit only on rows with complete Z-scores.

- The returned `DataWithClusters` has exactly the original rows and
  columns plus canonical-cluster and hard/soft confidence columns; rows
  not used in SOM/LPA get NA for every assignment diagnostic.

- The returned `DataWithClusters` is also full length, preserving one
  row per input row with NA posterior probabilities for rows excluded
  from SOM/LPA.

Z-score behavior:

- `ZScoreType = "Center and Scale"/"Center Only"/"Scale Only"` computes
  Z-scores from `df` via
  [`ZScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_CreateObject.md).

- `ZScoreType = "ZScoreObj"` projects Z-scores using an external
  `ZScoreObj` via
  [`ZScore_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_Project.md).

- `ZScoreType = "PreZScored"` uses existing Z-score columns in `df`
  as-is and does not re-zscore.

Elapsed fitting seconds are recorded in
`Specification$timing$fitting_seconds`. For the inverse-squared-distance
soft kernel, squared distances at or below `sqrt(.Machine$double.eps)`
are treated as zero. If any selected nearest nodes have zero distance,
they receive equal proximity weights and all other selected nodes
receive zero weight. Thus an exact codebook match uses that node's
mixture posterior, or the mean posterior of selected zero-distance nodes
if several match. Assignment ties select the first numbered component.
See
[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md)
for empirical novelty limits.

`ModelInfo_MClust$fit_table` uses the fit indices returned by tidyLPA's
mclust backend. AIC, AWE, BIC, CAIC, CLC, KIC, and SABIC are
likelihood/information criteria on tidyLPA's -2 log-likelihood scale,
for which lower values are preferred when comparing candidate fits
estimated on the same data. AIC = -2 LogLik + 2p, BIC = -2 LogLik + p
log(nodes), and ICL = BIC + 2 times node classification entropy, where p
is the mixture parameter count and classification entropy is minus the
summed log maximum node posterior probability. ICL is the negative of
mclust's criterion, so all three are lower-is-better; LogLik is
higher-is-better. ICL and LogLik are reported for review only and are
not part of the composite index. Entropy summarizes classification
separation (higher is better). With the default
`node_weighting = "uniform"`, these criteria describe the mixture fitted
to the SOM nodes, so the sample size in BIC is the number of nodes in
the mixture (`MixtureNodes`), not the number of participants; compare
them across candidates on one map, never across grid sizes. With
`node_weighting = "occupancy"` the nodes are weighted by their training
participants and the sample size is the participant count. `BoundaryPct`
is the share (0–1) of complete participants flagged as boundary
participants when the candidate is applied with soft assignment, and
`ClusterSizes` lists the candidate's participant cluster sizes under the
model's `assignment` rule, largest first. `ModelName` (EEI, VVI, EEE,
VVV) and `ModelLabel` describe the covariance model.
[`Cluster_ModelSelectionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_ModelSelectionTable.md)
formats the decision columns for reports. `MinProfileNodeN` and
`MaxProfileNodeN` are integer SOM-node counts in the smallest and
largest profile; the corresponding `*Proportion` fields divide those
counts by the total number of SOM nodes. `BLRTStatistic` and
`BLRTPValue` compare a k-profile model with k - 1 profiles under the
same covariance model. A small p-value supports the added profile's
statistical fit, but does not establish clinical meaning or
reproducibility; it is unavailable for k = 1. The raw `BLRTPValue`
remains in the table. When bootstraps were requested, its
candidate-review panel displays `-log10(BLRTPValue)` with a dashed
`0.05` p-value reference at `-log10(0.05)`.

Lifecycle settings are intentionally strict: `k_range` and `models` are
exploratory-only, while `final_k` and `final_model` are finalize-only.
Supplying settings from both modes is an error, even when an exploratory
setting equals its default.

Stability is assessed by refitting the full SOM/LPA pipeline on
independent participant subsamples drawn without replacement, then
mapping the complete reference cohort onto each refit.
`StabilityARI_Mean` is the primary reproducibility score: the mean
adjusted Rand index across these full-cohort participant partitions. It
can be negative when agreement is worse than chance.
`stability_fractions` can request an explicit deletion curve; the
existing 90% fit-table fields remain the primary review metrics, while
`Stability$deletion_curve` records every requested retention level.
Co-membership, split/merge, and profile-recovery diagnostics describe
whether instability is localized despite imperfect exact membership;
they never replace all-participant ARI. `StabilityJaccard_Mean` is the
mean label-matched, per-profile Jaccard recovery and is retained as a
descriptive diagnostic. `ReproducibilityScore` equals
`StabilityARI_Mean`; `StabilitySuccessRate` is reported separately.
`Reproducibility_scaled` is the candidate-table z-score used only by the
composite index and is not an independently interpretable
reproducibility measure.

The composite rank index (stored as `ahp_index`) is a weighted mean of
z-scores. Analytic Hierarchy Process weights can be supplied, but
candidates are not compared pairwise, and because each z-score is taken
across the candidates in the table, adding or removing candidates can
change the ranking. It is computed by:

1.  Z-scaling AIC, BIC, Entropy, and (when stability is run)
    reproducibility across candidate solutions (AIC/BIC are negated so
    that higher scaled scores are preferred).

2.  Taking their weighted mean. Weights are equal unless
    `criteria_weights` supplies them, either directly or as an Analytic
    Hierarchy Process pairwise-comparison matrix.

3.  Recommending the highest-scoring candidate among those marked
    `Eligible` (enough nodes per clustering variable and not
    over-parameterized).

The chosen weights, their method, and any consistency ratio are returned
in `ModelInfo_MClust$AHP`.

`MinProfileParticipantN` and `MinProfileParticipantProportion` give the
size of the smallest profile in training participants rather than SOM
nodes.

Phenotypes are learned by Mclust on the SOM node prototypes. Hard
assignment uses the best-matching node's Mclust class. Soft assignment
uses normalized inverse-squared distance weights to the nearest node
prototypes to combine their Mclust posterior probabilities;
[`SOM_ExplainAssignment()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_ExplainAssignment.md)
shows this calculation for chosen participants. `SoftEntropy` is the
normalized entropy of that participant-level probability vector (entropy
divided by `log(k)`) and `SoftMargin` is the largest minus
second-largest probability. `NodeProb_*` columns describe a SOM node's
Mclus posterior, whereas `SoftProb_*` columns describe a participant's
proximity-weighted membership. Boundary flags are confidence diagnostics
only: they do not remove, relabel, or suppress a participant during
training, stability scoring, or projection.

Changing `assignment` does not change SOM training or the fitted node
mixture. With the same seeds and selected model, node posteriors and
likelihood-based fit indices are identical. Both modes return a single
participant class; NodeN counts complete training participants on the
closest node, and Flag_OnePersonNode is NodeN == 1 (missing for
incomplete rows). Both are returned in DataWithClusters and
DataWithClusters. Probabilities measure ambiguity between clusters;
distance to node measures fit to the map. soft mode takes the largest
`SoftProb_*`. Hard and soft classes can therefore agree even when their
probability vectors differ, especially when nearby nodes belong to the
same phenotype. Exact soft-probability ties select the first class
deterministically. `Flag_NodeDisagreement` compares the canonical
participant class with the best-matching node's class; unmapped rows are
`NA`.

Each new fit uses one deterministic, seeded full-cohort batch SOM. Its
initial node prototypes, preprocessing, grid, topology, neighbourhood,
epochs, trained node prototypes, and node-level mixture are retained so
projection is completely frozen. Earlier fitted objects remain
projectable because projection uses their frozen map and mixture rather
than refitting either component.

Training `SOM_Distance` uses the cross-fitted reference by default.
`SOM_Distance_Training` is the full-map Euclidean distance, in Z-score
units, to the best-matching unit. Its square is the sum of the squared
per-variable full-map residuals, returned in
`ModelInfo_SOM$SOMFit$residuals` (`Resid_<variable>`).
`ModelInfo_SOM$SOMFit$variable_contribution` summarizes each variable's
share of training misfit, and each participant's largest contributor is
recorded in `Top_Distance_Variable` and `Top_Distance_Share`.

LPA model/profile combinations are fit one at a time so that failed or
warning-producing solutions are captured in diagnostics instead of
blocking the entire pipeline. Successful fits are retained and failed
fits are listed in `ModelInfo_MClust$diagnostics`.

## Data requirements

Name ordered factors explicitly in `variables` to include them. The
model uses their level ranks and applies the same ranks to new
participants.

Use one row per participant and numeric columns on comparable scales.
Check the number of complete rows available to train the map.

## Choosing the number of clusters

Use `method = "exploratory"` to compare cluster counts in `k_range` and
covariance structures in `models`. Use `method = "finalize"` with
`final_k` and `final_model` to fit the selected solution.

## Evaluating cluster quality

Compare information criteria, posterior probabilities and participant
counts. Check how many nodes support each group. Use
`stability_resamples` to assess how often the groups recur in
subsamples.

## Assigning new participants

Pass the fitted model and the new data to
[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md).
Find each participant’s best-matching node on the training map and use
its saved cluster assignment.

## Limitations

Participants mapped to the same node share its hard assignment.
Node-level probabilities can hide differences within a node.

## Model review and refinement

Start with `ModelInfo_MClust$fit_table`, the AHP recommendation, and
`fit_plot` to compare candidate model specifications and numbers of
profiles. AHP is a useful starting point, not an automatic final
decision: retain solutions whose fit, cluster size, and clinical
interpretability are all reasonable.

The Circular and Line SOM widgets show how the analysis variables vary
across the map; the Cloud widget shows the observations within map
cells. Use them to assess whether the candidate solution represents
coherent, interpretable phenotype patterns. Inspect
`SOMFit$node_occupancy` for empty or sparse cells, and the SOM-distance
plots for clusters with systematically poor map representation. The
posterior-probability plots in `ModelFit$plots` identify uncertain node-
or individual-level assignments.

If these diagnostics suggest a weak solution, reconsider the variables,
SOM grid dimensions, model family, or candidate `k` range and refit in
exploratory mode. Once a solution is selected, refit it with
`method = "finalize"`, `final_k`, and `final_model` to create the
reusable model for projection.

Set `stability_resamples` to a positive value to assess internal
reproducibility. Each 90% subsample refits the same candidate SOM/LPA
solution and projects the original participants back into it. Mean
adjusted Rand index summarizes whole-partition agreement; cluster-wise
Jaccard recovery identifies phenotypes that dissolve despite good
overall agreement. This is internal reproducibility, not
independent-cohort validation.

## Reviewing the candidates

Exploratory mode fits every combination of `k` and model family, so the
comparison is made once, on one table, rather than by refitting by hand.
`ModelInfo_MClust$fit_table` holds every candidate solution with its
information criteria, entropy, subsample reproducibility, and the
combined AHP index side by side.

A candidate missing from that table is never a mystery:
`ModelInfo_MClust$diagnostics$lpa_fit_diagnostics` records each fit's
status, runtime, warnings, and errors, so model families that fail to
converge or exceed the fit timeout show up there.

Once a solution is chosen, refit it on its own with
`method = "finalize"` to get the reusable, projectable model.

## SOM person-level columns

The following fields are aligned by .row_id. Node-level probabilities
are copied from the best-matching node; `SoftProb_*` blend the nearest
nodes. Under soft assignment Cluster is the maximum `SoftProb_*`
cluster. Under hard assignment Cluster is the node's cluster, while
`SoftProb_*`, entropy, margin and boundary diagnostics remain the same
blended person-level diagnostics.

- .row_id:

  Person-level unique internal row identifier, preserving input order.

- ID column:

  Person-level original identifier specified by id_var, retained
  unchanged.

- SOM_Node:

  Person-level best-matching SOM node; NA when unmapped.

- Cluster:

  Person-level reported numbered cluster, using the saved assignment
  policy.

- NodeCluster:

  Node-level cluster of the person's best-matching node.

- Cluster_Hard:

  Node-level numbered cluster inherited from that node.

- Cluster_Soft:

  Person-level maximum-probability `SoftProb_*` cluster.

- NodeProb_1...k:

  Node-level Mclust probabilities of the best-matching node.

- NodeProbMax:

  Node-level largest `NodeProb_*` value.

- NodeUncertainty:

  Node-level one minus NodeProbMax.

- NodeProbAssigned:

  Node-level probability for the person's reported Cluster.

- SoftProb_1...k:

  Person-level probabilities blended over saved soft_n_nodes nearest
  nodes.

- MembershipProbability:

  Person-level probability of reported Cluster: `SoftProb_*` in soft
  mode, node posterior in hard mode.

- SoftEntropy:

  Person-level entropy of `SoftProb_*`, normalized to 0-1.

- SoftMargin:

  Person-level largest minus second-largest `SoftProb_*` probability.

- Flag_BoundaryParticipant:

  Person-level margin below or entropy above the saved thresholds.

- BoundaryReason:

  Person-level low_margin, high_entropy or both; NA when not a boundary.

- NodeN:

  Node-level count of complete training people assigned to the node.

- Flag_OnePersonNode:

  Node-level indication that NodeN equals one.

- Flag_NodeDisagreement:

  Person-level reported Cluster differs from NodeCluster.

- SOM_Distance:

  Projected person-level distance to the frozen full map; absent from
  training, which uses SOM_Distance_CrossFit.

- SOM_Distance_Training:

  Person-level distance to the full training map, retained for map
  diagnostics.

- SOM_Distance_CrossFit:

  Person-level held-out fold-map distance, available in training.

- SOMDist_z_overall:

  Person-level standardized distance against cross-fitted training
  distances.

- SOMDist_percentile_train:

  Person-level distance percentile in the cross-fitted training
  reference.

- train_mean_dist:

  Person-level lookup of the cross-fitted mean distance for reported
  Cluster.

- train_sd_dist:

  Person-level lookup of the cross-fitted distance SD for reported
  Cluster.

- train_p90:

  Person-level lookup of the cross-fitted 90th distance percentile for
  reported Cluster.

- train_p95:

  Person-level lookup of the cross-fitted 95th distance percentile for
  reported Cluster.

- train_p99:

  Person-level lookup of the cross-fitted 99th distance percentile for
  reported Cluster.

- NoveltyP:

  Cross-fitted empirical novelty p-value (conformal-style) against
  held-out training distances; calibration is empirical, without a
  split-conformal finite-sample validity guarantee.

- NoveltyQ:

  Person-level BH-adjusted NoveltyP in projection, informational only.

- Flag_NewGroupMember:

  Person-level membership of a recurring candidate group, in projection.

- Flag_OutsideTrainingRange:

  Person-level indication of an observed input value outside training
  bounds.

- DistanceFit:

  Person-level Typical, Unusual or Outlier from cross-fitted NoveltyP at
  0.01/0.001, with the minimum-tail fallback below finite-reference
  resolution. NA when unmapped.

- Membership:

  Person-level Clear or Uncertain from the saved boundary flag; Not
  assessed for probability-free workflows. NA when unmapped.

- FitClass:

  Cohort-contextual priority: Not mapped, candidate-group member,
  Outlier, Unusual profile, Uncertain membership, Good fit.

- FitClass_Person:

  Projection-only, cohort-independent priority: Not mapped, Outlier,
  Unusual profile, Uncertain membership, Good fit.

- FitSummary:

  Plain-language Membership and DistanceFit together, e.g. "Clear
  member, far from map"; neither answer hides the other.

- Top_Distance_Variable:

  Person-level variable name contributing most to full-map squared
  distance.

- Top_Distance_Label:

  Person-level frozen training label of Top_Distance_Variable.

- Top_Distance_Share:

  Person-level fraction of full-map squared distance contributed by that
  variable.

- Resid\_\*:

  Person-level signed standardized-variable residuals, with NA rows for
  unmapped people.

FitClass is Not mapped (incomplete data) for unmapped people. Good fit
requires Typical distance and Clear or Not assessed membership.
Candidate-group Probability-free SOM workflows omit Uncertain
membership. Training requires enough complete people for fitting and
cross-fitting; all-incomplete training cannot fit a map. Projection has
no minimum cohort size, but cohort tests, ranges and groups are
uninformative for very small cohorts.

## Output names and types

Training DataWithClusters keeps SOM_Distance_CrossFit (held-out fold-map
distance) and SOM_Distance_Training (in-sample full-map distance),
without the SOM_Distance duplicate. Projection SOM_Distance is distance
to the frozen full-data map. Original input row order is retained and
row names are reset. Internal .row_id is visible in DataWithClusters
only when id_var is absent; residual/reference tables retain row keys
for joins, including duplicate user IDs. Top_Distance_Variable retains
the variable name; Top_Distance_Label displays the frozen training
label, falling back to the name. Specification\$variable_labels stores
that mapping for cohorts without labels.

The fit table keeps integer MixtureParameters (mclust's actual
free-parameter count) and MixtureNodes. Duplicate parameters, n and
WeightedParameterCount, and opaque prob_min/prob_max are removed.
EffectiveSampleSize remains the separately meaningful weighted
observation count. Node cluster shares retain explicitly named
proportion columns. EEE/VVV criteria now use the correct parameter
count; this can change recommendations and requires refitting for
previously saved candidate reviews. Projection never reselects an old
model.

ahp_sensitivity uses Scheme, readable Weights, exact named numeric
WeightValues, TopModel, integer TopK and RecommendationRank. Schemes
include Equal weights, AIC only and Without boundary %. Boundary grids
use Margin, Entropy and BoundaryPct (a 0-1 share), preserving the 15
standard pairs in their original order and appending a nonstandard
current pair once. Observed counts and generated node indices are
integer; expected/averaged quantities remain numeric.

## Current output layout

DataWithClusters is the only training assignment table; Stability occurs
only at the top level. ModelFit contains node and boundary diagnostics
and plots; it replaces ProbFit without an alias.
Specification\$candidate_grid is removed: ModelInfo_MClust\$fit_table is
the candidate table. Candidate plots are plots\$fit_plot: ineligible
points are faded, lines have constant opacity, without recommendation
highlighting. Mean membership is solid and the lowest cluster mean
dashed. Configuration is in Specification. Training retains cross-fitted
NoveltyP but no novelty flags. Training DistanceFit and Membership
combine into FitClass (Good fit, Uncertain membership, Unusual profile,
Outlier, or Not mapped). Default ranks put about 1% in the
Unusual/Outlier tail. Specification\$distance_fit records thresholds and
finite-reference fallback rules. Projection chooses its own novelty
thresholds; all probability diagnostics and groups are under
ProjectionFit, including ProjectionFit\$groups.
NodePosteriorMean/NodePosteriorMedian summarize node posteriors. The
display-only MeanMembershipProb and MinClusterMeanMembershipProb
summarize each complete person's blended probability for their reported
cluster, including hard assignment.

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

[`kohonen::supersom()`](https://rdrr.io/pkg/kohonen/man/supersom.html)
fits the map.
[`tidyLPA::estimate_profiles()`](https://data-edu.github.io/tidyLPA/reference/estimate_profiles.html)
fits the mixture models with `mclust`. The interactive map plots use
`aweSOM`.

Wehrens R, Kruisselbrink J (2018). Flexible Self-Organizing Maps in
kohonen 3.0. Journal of Statistical Software, 87(7), 1-18.
[doi:10.18637/jss.v087.i07](https://doi.org/10.18637/jss.v087.i07)

Boelaert J, Ollion E, Sodoge J (2022). aweSOM: Interactive
Self-Organizing Maps. R package version 1.3.
[doi:10.32614/CRAN.package.aweSOM](https://doi.org/10.32614/CRAN.package.aweSOM)

Rosenberg J, Beymer P, Anderson D, Van Lissa C, Schmidt J (2018).
tidyLPA: An R Package to Easily Carry Out Latent Profile Analysis (LPA)
Using Open-Source or Commercial Software. Journal of Open Source
Software, 3(30), 978.
[doi:10.21105/joss.00978](https://doi.org/10.21105/joss.00978)

Scrucca L, Fraley C, Murphy TB, Raftery AE (2023). Model-Based
Clustering, Classification, and Density Estimation Using mclust in R.
Chapman and Hall/CRC. ISBN 978-1032234953.
[doi:10.1201/9781003277965](https://doi.org/10.1201/9781003277965)

Saaty TL. *The Analytic Hierarchy Process*. McGraw-Hill, 1980. Kohonen
T. Self-organized formation of topologically correct feature maps.
*Biological Cybernetics*. 1982;43:59-69. Scrucca L, Fop M, Murphy TB,
Raftery AE. mclust 5. *J Stat Softw*. 2016;71(4):1-29.
[doi:10.18637/jss.v071.i04](https://doi.org/10.18637/jss.v071.i04)
Celeux G, Soromenho G. An entropy criterion for assessing the number of
clusters in a mixture model. *J Classification*. 1996;13:195-212.
Cavanaugh JE. A large-sample model selection criterion based on
Kullback's symmetric divergence. *Stat Methodol*. 1999;61:165-180.
Sclove SL. Application of model-selection criteria to some problems in
multivariate analysis. *Psychometrika*. 1987;52:333-343. Nylund KL,
Asparouhov T, Muthen BO. Deciding on the number of classes in latent
class analysis and growth mixture modeling. *Struct Equ Modeling*.
2007;14:535-569. Akogul S, Erisoglu M. An approach for determining the
number of clusters in a model-based cluster analysis. *Entropy*.
2017;19:452.

## See also

[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md),
[`Cluster_CompareModels()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareModels.md),
[`Cluster_CompareMethodStability()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareMethodStability.md)
