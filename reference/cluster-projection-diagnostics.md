# Interpreting cluster projection diagnostics

Use this reference to interpret the results of
[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md).
Start with the participant assignments and the cohort summary. The
sections on nodes, marker drift and candidate groups apply to
self-organizing maps (SOMs). Other methods return the diagnostics
supported by that model.

## Where to look

- `DataWithClusters` contains the assignments in input order. For
  mixture models, check whether the assignment is uncertain even when
  the participant resembles the training cohort.

- `ProjectionFit$summary` summarizes the projected cohort.

- `ProjectionFit$missingness$patterns` describes which measurements were
  missing and how often the reduced set recovered the reference
  clusters.

- For a SOM, check `ProjectionFit$cohort_shift` for differences between
  cohorts and `ProjectionFit$variable_drift` for individual
  measurements.

## Projecting without variables

Missing columns and person-level NAs are masked automatically. Each
distinct missingness pattern is calibrated once, including patterns with
few people. Scaling always comes from training, and original cluster
numbers are retained. If all training variables are absent, projection
stops. If more than half are absent, the function issues a warning.
Check that variable types and factor levels match those used to fit the
model.

Gaussian mixtures on people and latent class models use exact marginals.
SOM, k-means, hierarchical and PAM restrict frozen prototypes to
observed variables. HDBSCAN uses its frozen nearest-core approximation.
PCA/MCA use least-squares coordinates; this weakest case warns because
the remaining variables must capture the components. Rank-deficient
loadings use the minimum-norm solution. Assignment with NAs assumes
values are missing at random given the observed variables; it does not
impute missing values.

Calibration uses, in order, a valid exact reference prepared by
[`Cluster_PrepareMask()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PrepareMask.md),
training rows with stored frozen fold scorers, then the synthetic
reference. No projection or calibration refits an engine. Older full
models without fold scorers use synthetic calibration. Older shareable
models without synthetic summaries must be re-exported.

Synthetic numeric references are Gaussian within clusters or pooled SOM
node groups on the training z-scale (or saved input coordinate scale).
Categorical references use class-conditional item probabilities. Gower
draws variables independently conditional on cluster. HDBSCAN noise uses
overall training means and covariance. These are distributional
approximations, not external validation or a finite-sample conformal
guarantee. Categorical novelty tails are conservatively anchored to
exported full-variable held-out quantiles, scaled by the
observed-variable proportion; this correction is recorded in the cached
reference's `categorical_tail_transport`. Synthetic recovery compares
masked labels with full-variable projected labels; its separate
synthetic baseline compares generating labels with full-variable
assignments.

`ProjectionFit$mask_check` reports mean ARI and cluster recovery, with
`calibration_source` (`prepared`, `training_rows` or `synthetic`).
Multiple patterns retain separate checks and use an equally weighted
mean ARI across distinct calibratable patterns.
[`Cluster_PlotMaskRecovery()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotMaskRecovery.md)
displays their recovery. `ProjectionFit$missingness$patterns` reports
counts, percentages, recovery and sources. Cohort diagnostics compare
compatible patterns and report their own N; structure uses
pairwise-complete correlations on variables meeting cohort coverage. Its
interpretation can change when the retained variables change.

When masking occurs, `DataWithClusters` adds `VariablesUsed`,
`MissingVariables` (semicolon separated), `MaskRecall`, and
`Flag_UnreliableCluster`. Complete people retain the existing unmasked
rule. Without missing columns or NAs, existing person-level columns are
unchanged. Returned projections cache aggregate calibration for reuse.

## Reading SOM projection plots

In the novelty histogram, the horizontal line shows the expected number
per bin if NoveltyP were uniformly distributed. The vertical line marks
the cutoff for the group search. In the plot by cluster, compare each
cluster's proportion below that cutoff with the dashed line showing the
expected proportion. Points on the map are spread out within each node
so that participants who share a node are easier to see.

## SOM + Mclust novelty

- Is this person outside the training data?:

  Each projected person's distance to their best-matching node is
  compared with the training people's distances (cross-fitted).
  `NoveltyP` is the cross-fitted empirical novelty p-value
  (conformal-style), (1 + training people at least as far) / (n + 1),
  interpreted using held-out calibration rather than an exact
  finite-sample guarantee for the final full-data map. `NoveltyQ` is its
  Benjamini-Hochberg adjustment across the projected cohort, for
  information only. DistanceFit separates Typical (NoveltyP \>
  unusual_alpha), Unusual (outlier_alpha \< NoveltyP \<= unusual_alpha),
  and Outlier (NoveltyP \<= outlier_alpha); defaults are 0.01 and 0.001
  respectively. When an alpha is below 1 / (n_ref + 1), its rule uses
  the minimum-p tail: farther than every cross-fitted reference distance
  in projection. A message and Specification\$projection\$distance_fit
  record this fallback. Training uses held-out training ranks and
  records its rule under Specification\$distance_fit. Membership is
  Clear or Uncertain according to the saved boundary flag;
  probability-free SOM workflows use Not assessed. DistanceFit and
  Membership are NA only for unmapped people. Flag_Outlier follows the
  distance rule. Flag_Unusual remains the group-screen indicator, not
  the Unusual distance label. Top_Distance_Variable and
  `Top_Distance_Share` name the variable that contributes most to the
  distance.

- Does the cohort as a whole differ from training?:

  `ProjectionFit$cohort_shift` has one row per test (Test, Question,
  Statistic, StatisticName, Expected, P, EffectSize, EffectName,
  NoShiftLow, NoShiftHigh, NoShiftMedian, WithinNoShift, Reference): a
  one-sided rank test that projected distances are larger (statistic =
  probability that a projected person is farther than a training person;
  0.5 = no shift), a Kolmogorov-Smirnov test of the distance
  distribution, a beta-binomial test of the share with
  `NoveltyP <= group_screen_alpha`, and Monte Carlo two-sample
  chi-square testing of node occupancy. Both cohorts' counts are
  estimates. Cluster prevalence has no valid P value because the
  clusters were learned from training: P is NA, and its chi-square
  statistic, effect and range are descriptive only. Effects are
  probability of superiority (ties weighted one half), KS D, excess
  unusual share, and node/cluster Jensen–Shannon divergence. EffectName
  distinguishes Node occupancy (Jensen-Shannon divergence) from Cluster
  prevalence (Jensen-Shannon divergence), including their summary row
  labels. All five rows include size-matched ranges; distance and
  occupancy effects use replacement samples. NoShiftLow and NoShiftHigh
  are 2.5th/97.5th percentiles for distance superiority and
  unusual-share excess; KS D and divergences use zero/95th percentile.
  NoShiftMedian is the resampled median, and WithinNoShift is inclusive
  range membership, except cluster prevalence has WithinNoShift = NA:
  its range excludes map and mixture training uncertainty and is too
  narrow. Reference identifies cross-fitting or the training count
  source. Ranges exclude map-training uncertainty. Fold tables are
  diagnostics only. For unusual share, let k = floor(group_screen_alpha
  \* (n + 1)) for n reference people. Predictive draws use a Beta(k, n +
  1 - k) rate then a binomial count; the excess test uses the matching
  upper tail. When k = 0, the limiting rate is zero: P = 1 for no
  unusual people and P = 0 otherwise. Models without cross-fitted
  distances must be refitted before projection. The printed verdict
  leads with people, then effects and their ranges; valid inferential
  p-values remain in the table, with NA for cluster prevalence.

- Do unusual people form a new group?:

  People with `NoveltyP <= group_screen_alpha` are `Flag_Unusual`. For
  each map node the neighbourhood consists of other nodes within 1.01
  map units (Euclidean centre distance, excluding the centre itself). A
  one-sided beta-binomial test compares the number of unusual projected
  people with that neighbourhood's own training rate (beta shapes are
  training unusual count + 10 \* chance rate and training non-unusual
  count + 10 \* (1 - chance rate), allowing training-rate uncertainty);
  neighbourhoods significant at Holm-adjusted P \< 0.05 are merged only
  through adjacent significant centre nodes. Each unusual person belongs
  to one group: lowest covering significant neighbourhood Holm P, then
  lowest group number. Minimum size is applied after ownership, without
  reassigning people from undersized groups. Qualifying groups must
  recur across novel_group_min_screens levels; overlap is the
  intersection divided by the smaller group's size. Spread remains
  descriptive.

`ProjectionFit$groups$groups` reports selected-screen groups, including
non-candidates. Clusters lists members' reported Cluster values;
NodeClusters retains node labels. ScreensSupported lists qualifying
matching screen levels and NScreens counts them. Candidate requires
qualification at the selected level and enough screens. Non-recurring
groups are labelled by screen count; undersized groups retain a
below-minimum-size label. Empty groups are omitted. screen_sensitivity
retains qualifying CandidateN/MemberN/Members and adds
RecurringCandidateN/RecurringMemberN/RecurringMembers. Levels are 0.01,
0.05, 0.10 plus group_screen_alpha, independently of the person-fit
thresholds. Insufficient levels yield no candidates and an explanatory
message. `ProjectionFit$groups$verdict` reports how many participants
belong to recurring groups, the percentage of participants with complete
data they represent and the number of groups. The summary includes
`NewGroupMemberN` and `NewGroupMemberShare`.

FitClass has the following priority, highest first: Not mapped
(incomplete data), Member of candidate new group, Outlier, Unusual
profile, Uncertain membership, Good fit. Good fit means Typical distance
and Clear membership (or Not assessed). Uncertain membership means
Typical distance and Flag_BoundaryParticipant is TRUE. Probability-free
SOM workflows omit Uncertain membership. An outlier inside a candidate
group is labelled as a group member: count outliers with Flag_Outlier,
not FitClass.

ProjectionFit\$fit_table cross-tabulates DistanceFit (Typical, Unusual,
Outlier, Not mapped, and Total) against Membership (Clear, Uncertain,
Not assessed), plus row and column Total. Unmapped counts appear in the
Not mapped row's Not assessed cell for this aggregate table only; person
Membership stays NA. The grand total is input size; membership summary
shares exclude unmapped people.

NoveltyP is a cross-fitted empirical novelty p-value (conformal-style)
for the null hypothesis that this person comes from the same population
as training: (1 + count of cross-fitted training distances at least as
large) / (n_ref + 1). Its intended null calibration is uniform, up to
discrete resolution and conservative ties; nominal tail shares require
empirical checking in same-population people. This is one test per
person with no multiplicity correction. The smallest projected value is
1 / (n_ref + 1). Cross-fitting calibrates against held-out maps, rather
than giving an exact exchangeability guarantee for a final full-training
map. Training ranks exclude the person's own distance and have
resolution 1 / n_ref; default training tail labels are therefore
rank-calibrated, not independent validation results.

DataWithClusters is the only projected person table, retaining input
rows, identifiers and covariates together with SOM_Node, SOM_Distance,
NodeCluster, distance percentiles, probabilities, flags and FitClass.
Projected node diagnostics and plots remain under ProjectionFit;
ModelInfo_SOM and ModelInfo_MClust are retained.

`ProjectionFit$summary` is a one-page snapshot with columns Metric
(plain label), Value (character; probabilities and percentiles have
three decimals, percentages one decimal), N (integer count when
relevant), OutOf (integer denominator), and Note (character caveats).
Rows are ordered as follows:

- People projected, mapped, and not mapped (incomplete data): counts.

- DistanceFit Typical/Unusual/Outlier and Membership Clear/Uncertain/Not
  assessed: counts and shares of mapped people.

- Good fit, Member of candidate new group and Not mapped FitClass
  levels: share of all input people, with count and denominator.

- New-group screen (NoveltyP \<= group_screen_alpha), beyond training,
  and new-group members: counts and shares of mapped people, including
  overlapping flags. The screen Note explains that it is only for groups
  and about 5% are expected by chance at the default alpha.

- Candidate new groups: count of recurring candidate groups.

- Median NoveltyP and median distance percentile (0-1): mapped people.

- Cohort shift: one row per effect, preserving the full verdict text and
  the cluster-prevalence caveats in Note. Value contains only the effect
  and no-shift range; the full text also remains in cohort_verdict.
  Occupancy and prevalence labels include their distinct EffectName
  values.

- Excess residual contribution 1-3: variables with the largest
  ShareOfExcess and their percentage contributions. When the total
  ExcessSqResidual over variables is zero or negative, these are
  replaced by Value = none in row 1 and NA in rows 2-3, retaining all
  three row labels. Missing residual references remain unavailable
  rather than being interpreted as no drift.

- Each numbered cluster's projected share followed by its training
  share, with counts and mapped denominators.

Unavailable diagnostics are NA, including cohort diagnostics when nobody
maps. Counts of mapped and unmapped people remain available. Singleton
and two-person cohorts are supported; cohort inference and groups are
uninformative. `ProjectionFit$by_cluster` summarizes distance,
probability, outlier, unusual, new-group and uncertain shares by the
reported numbered cluster. `ProjectionFit$out_of_support` records
variables with projected values beyond the observed training range;
these produce a warning but complete cases are still mapped. For
shareable models, exported bounds describe an envelope of pooled group
means rather than exact individual extrema; the range policy is recorded
by Cluster_CreateShareableModel().

Soft assignment always uses saved soft_n_nodes, soft_kernel,
soft_bandwidth and boundary thresholds. Gaussian bandwidth is never
estimated from projected people; missing legacy bandwidth is recovered
from training where possible. Novelty distances, p-values, outliers,
node occupancy and group membership use the nearest node and are
independent of soft assignment settings. Cluster- stratified outputs
always use the reported Cluster.

SoftEntropy is entropy normalized to 0-1; SoftMargin is largest minus
second largest soft probability. Flag_BoundaryParticipant is margin
below, or entropy above, the saved thresholds; BoundaryReason records
which condition holds. These fields, MembershipProbability and
SoftProb\_\* persist in training and projected DataWithClusters,
including outliers and group members. Unmapped result values are NA and
FitClass is Not mapped (incomplete data). Hard mixture assignment still
uses soft boundary flags for uncertainty; probability-free workflows do
not assign Uncertain membership, but retain all six shared FitClass
factor levels. ProjectionFit exposes projected boundary_summary
(BoundaryReason, N, Share) and boundary_threshold_grid (Margin, Entropy,
BoundaryPct). The grid keeps its 15 rows/order and appends the saved
threshold pair only if absent. BoundaryPct and Share are 0-1 shares;
percentages are display formatting only. For each cluster, review the
proportion of participants near a boundary and the distribution of
entropy and margins in `ProjectionFit$by_cluster`. Undefined probability
measures are NA.

`ProjectionFit$variable_drift` includes `ProjMedianSqResidual` and
`TrainMedianSqResidual` (per-variable median squared residuals) and
`MedianSqResidualRatio` (projected divided by reference median), leading
ratios and sorted descending. Zero training medians yield NA, sorted
last. Drift plots lead with the median; mean columns remain available.
`ProjectionFit$policy$residual_reference` identifies the residual
source, and `policy$no_shift_benchmark` describes conditional
size-matched resampling.

`ProjectionFit$policy` records the novelty and probability settings.
`by_cluster$MeanProbability` and probability plots describe the reported
Cluster; node probabilities remain separately available. Circular and
Line widgets accept tibbles as well as data frames. Projection widget
creation preserves the caller's random stream, including an initially
absent seed. `ProjectionFit$plots` contains projected-distance, QQ,
novelty p-value histogram (flat when the cohort resembles training),
unusual share by cluster, frozen-grid and fit-class views.
`ProjectionFit$plots$individual_ProbAssignedDensity` uses a 0–1 density
when assignment probabilities vary; when they are essentially constant,
it uses an explicit spike/rug display instead of an uninformative empty
density.

## Empirical novelty calibration

NoveltyP is a **cross-fitted empirical novelty p-value
(conformal-style)**. Reference distances come from maps trained without
each person, while projected people are scored on the final full-data
map. Split-conformal finite-sample validity is not guaranteed;
calibration is empirical. The default is five balanced folds
(`crossfit_folds` at fitting, recorded in `Specification$crossfit`): SOM
maps are refitted within folds using the selected grid size, topology
and epochs. Full-data preprocessing is held fixed; it is not
re-estimated within folds. Grid selection and the mixture are not
refitted within folds. See
[`Cluster_PlotNoveltyCalibration()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotNoveltyCalibration.md)
for held-out, same-population checks. The inclusive tie rule and
finite-rank resolution described above still apply.

## Person and cohort-contextual classification

`DataWithClusters$FitClass_Person` depends on each person's data and the
frozen model, with priority: Not mapped, Outlier, Unusual profile,
Uncertain membership, Good fit. It uses the same resolved distance
thresholds and boundary rule as FitClass, without candidate-group
membership. `FitClass` remains cohort-contextual: its candidate-group
level depends on who else is projected and takes precedence over the
other mapped-person labels. Its existing six levels, including Not
mapped (incomplete data), are retained.

## Reporting p-values and no-shift ranges

`ProjectionFit$cohort_shift` adds `PResolution` and `NResamples`,
without changing P. Distance shift uses a one-sided asymptotic Wilcoxon
test (`exact = FALSE`); distance distribution uses
[`stats::ks.test()`](https://rdrr.io/r/stats/ks.test.html) with its
default exact/asymptotic selection. Unusual-share excess uses an
analytic beta-binomial upper tail. Node occupancy uses a fixed-margin,
two-sample chi-square Monte Carlo test, default 2000 replicates. Marker
structure uses rank-network label permutations (default 2000), with a
plus-one numerator and denominator. Monte Carlo/permutation resolution
is `1 / (B + 1)`; non-resampled tests have NA resolution/count. Cluster
prevalence has no valid P and both fields are NA. Degenerate occupancy
tests that need no simulation also have NA resolution/count. Printed
output shows values at their resolution as `< resolution`, and analytic
zeros as `< 1e-16`, without changing stored numbers.

`Specification$projection$no_shift` records the actual settings. The
five distance/occupancy ranges default to 500 resamples. Each draw
independently samples with replacement from the training reference, at
training size n and mapped projection size m. Distance values are
cross-fitted distances; node and cluster assignments come from the final
full-data model. The unusual-share range instead uses the beta-binomial
predictive construction above. Quantiles use R type 7: distance
superiority and unusual-share excess use 2.5th/97.5th percentiles; KS D
and occupancy divergences use zero/95th percentile; medians use the 50th
percentile. No preprocessing, maps or mixtures are refitted. Marker
structure uses a separate procedure: default 200 random splits without
replacement of full-model training z-scores, in the comparison size
ratio with each part at least two people, with zero/95th percentile
bounds and the median of the split maxima. A range and a test's P can
disagree because they use different reference procedures and answer
different questions. No-shift ranges describe sampling variability; they
are not practical-equivalence margins.

## Candidate-group settings and profiles

`Specification$projection$novel_group` records the map radius, centre
exclusion, screening levels, ten-pseudo-person beta-binomial prior,
adjustment, merging, ownership, recurrence and minimum-size rules. Holm
adjustment covers all map-node neighbourhood tests separately at each
screening level, using adjusted P \< 0.05. Levels are the unique sorted
union of 0.01, 0.05, 0.10 and group_screen_alpha. The default recurrence
requires qualifying groups in at least two levels (including the group's
own screen), with intersection divided by smaller membership at least
0.5. The default minimum of 10 is a configurable pragmatic safeguard
against tiny groups; it has no calibrated power or error-rate guarantee.
People above unusual_alpha but at or below group_screen_alpha can be
group members, so the share of new-group members can exceed the
distance-flagged share. `ProjectionFit$groups$groups` includes N, Nodes,
MeanZ and MedianZ (the marker-wise median z-profile of members) for
coherence review. Elapsed projection seconds are recorded in
`Specification$timing`.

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

## See also

[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md),
[`Cluster_PlotMaskRecovery()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotMaskRecovery.md),
[`Cluster_CompareStructure()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareStructure.md),
[`Cluster_ExportProbabilities()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_ExportProbabilities.md)
