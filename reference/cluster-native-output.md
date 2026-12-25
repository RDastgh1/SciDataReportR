# Native non-SOM clustering output

Find cluster assignments, membership scores and fit diagnostics in
models fitted without a self-organizing map.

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

## In-sample novelty screen

Projected DataWithClusters also retains the informational
NoveltyP_InSample. It is (1 + number of finite training scores at least
as large as the projected score) / (n + 1), with conservative ties and n
finite reference scores. This separate column decides no flags or
classes and performs no extra refitting; the cross-fitted NoveltyP above
decides DistanceFit.

Scores use the frozen model and preprocessing, with the direct exemplar
self-match corrections below for training references. Gaussian mixtures
use negative log mixture density over all components including mixing
weights, not assigned-component Mahalanobis distance. Latent class uses
negative log marginal response-pattern likelihood, summed over classes,
not membership ambiguity. K-means uses distance to the nearest frozen
centroid; hierarchical and Gower + PAM use distance to the nearest
frozen medoid under the projection rule; HDBSCAN uses distance to the
nearest frozen training core for projected people. HDBSCAN training
references instead use the nearest core other than the scored person's
own row; a lone core without another core has no finite reference score.
Distinct duplicate people can legitimately retain zero distances. There
is no clustering refit or cross-fitting.

Hierarchical and Gower + PAM each have one medoid per cluster, so there
is no other same-cluster medoid to use. Actual medoid rows are excluded
from the reference at every medoid share (including large shares in
small cohorts), rather than substituting a distant other-cluster medoid.
Exclusion uses row identities/indices, not all zero distances: duplicate
non-medoid people remain. Only 2 of 400 rows (0.5%) are excluded in the
simulation below. Singleton centroid rows in k-means and PCA + k-means
are likewise excluded; ordinary centroid references and all four
likelihood-based references are unchanged. Notes describe exclusions,
and n counts the remaining finite reference scores. Projecting a
training person back may include their own exemplar, so exact agreement
with the leave-one-out reference rank is not expected for HDBSCAN. These
self-match corrections affect only the informational reference; they do
not set training distances, assignments or the cross-fitted fit
decisions.

PCA + Mclust, PCA + k-means and MCA + Mclust add squared reconstruction
error from the retained subspace. The combined score is (main - training
mean main) / training SD main + (error - training mean error) / training
SD error. Both terms therefore have equal training-SD units; no
projected-cohort moments are used. PCA error is the squared orthogonal
residual in the frozen scaled input coordinates. MCA error is the
squared residual of indicator row profiles, centered on training
category masses and divided by their square roots, in the retained MCA
subspace (chi-square geometry). If that MCA geometry is unavailable,
both reference and projected scores use the main score alone, with an
explanation in Note. Roundoff-sized reconstruction errors are zeroed.
Each SD has a numerical floor sqrt(.Machine\$double.eps) times max(1,
training mean absolute value), including constant-error cases.

The two added summary rows are Median NoveltyP (in-sample), rounded to
three decimals, and Profiles with NoveltyP (in-sample) at or below 0.01,
with count N, percentage Value and scorable OutOf. The fixed 0.01 screen
is informational; it decides no flags or classes and is not evidence of
a new phenotype group. Missing inputs, non-finite scores (including
zero-likelihood patterns), or absent finite references yield NA. No
scorable people gives Value "unavailable" with the reason in Note. Fewer
than 99 finite reference scores cannot yield a value at or below 0.01;
Note states that limitation. An all-noise HDBSCAN informational screen
remains unavailable (no cores); such a finalized model now errors
because cross-fitted calibration is impossible.

This in-sample reference is optimistically fitted and can be
anti-conservative: the nominal 0.01 or 0.05 screen is not a calibrated
false-positive rate. A fixed made-up one-population test (seed 23492;
600 people, 400 fitted and 200 projected) observed these shares, with no
tuning to the results:

|               |                  |                  |
|---------------|------------------|------------------|
| Pipeline      | At or below 0.01 | At or below 0.05 |
| Mclust        | 3.0%             | 5.5%             |
| k-means       | 1.5%             | 5.5%             |
| PCA + Mclust  | 1.0%             | 5.0%             |
| PCA + k-means | 1.0%             | 4.5%             |
| HDBSCAN       | 2.5%             | 4.5%             |
| Gower + PAM   | 1.5%             | 5.0%             |
| Latent class  | 1.5%             | 7.5%             |
| MCA + Mclust  | 1.0%             | 3.5%             |
| Hierarchical  | 1.0%             | 5.0%             |

The simulation uses two equally likely groups, six correlated continuous
variables, and six conditionally generated three-level items for the
categorical workflows. It fixes two clusters/classes, covariance model 6
for mixtures, three retained components for PCA/MCA, latent-class nrep
2, and HDBSCAN minPts 5 and epsilon 0; other settings use their
defaults. HDBSCAN's former 100% at 0.05 was a self-match artifact,
corrected by the leave-one-out reference; it is now 4.5% in this
unchanged simulation. The fitted models remain in-sample, so this
correction is not full calibration. These are one-realization
diagnostics, not general performance estimates; some observed shares are
below the nominal cutoff. These historical rates describe
NoveltyP_InSample, not the cross-fitted decision-making NoveltyP.

## See also

[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md),
[`Cluster_ExportProbabilities()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_ExportProbabilities.md)
