#' Project cases through a fitted clustering model
#'
#' @description Projects `data` through the frozen preprocessing, reduction,
#' and clustering layers stored in `object`. Dispatch is determined by the
#' fitted model's `Pipeline_*` class; callers do not select a method-specific
#' projector.
#'
#' @param object A finalized object returned by `CreateClusterModel_*()`.
#' @param new_df Deprecated alias for data, accepted by every method.
#' @param data New data to project into the frozen cluster structure.
#' @param distance_reference SOM distance reference for the novelty
#'   p-values and distance diagnostics: `crossfit` (default), `loo`, or
#'   `training`. Cross-fitting trains independent fold maps; legacy models
#'   message a fallback to LOO (or training if LOO cannot be recovered).
#'   Residual drift uses matching cross-fitted summaries when available;
#'   LOO and training use training residuals, explicitly stated in policy.
#'   Variable drift includes mean and median squared-residual ratios.
#' @param novel_group_min_n Minimum unusual people in a group for it to be a
#'   candidate new phenotype (default 10).
#' @param ... Method-specific projection options. SOM + Mclust accepts its
#'   documented novelty and membership controls. Unknown arguments error;
#'   supported deprecated aliases retain their warnings or migration errors.
#' @return A method-specific projection result with the common `ProjectionFit`
#'   contract and `ProbFit` assignment table.
#'
#' @section SOM + Mclust novelty: three questions, answered separately:
#' \describe{
#'   \item{Is this person outside the training data?}{Each projected person's
#'     distance to their best-matching node is compared with the training
#'     people's distances (cross-fitted by default). `NoveltyP` is the
#'     conformal p-value (1 + training people at least as far) / (n + 1),
#'     interpreted using held-out calibration rather than an exact finite-sample
#'     guarantee for the final full-data map. `NoveltyQ` is its
#'     Benjamini-Hochberg adjustment across the projected cohort, for information
#'     only. `Flag_Outlier` is `NoveltyP <= novelty_alpha` (default 0.01),
#'     independent of cohort size. `Flag_BeyondTraining` means strictly farther
#'     than every selected training reference distance and does not alter
#'     `FitClass`. Training flags rank cross-fitted distances: about 1% are
#'     flagged by construction, limited by sample size and ties. Training
#'     output omits `NoveltyQ` and includes `Flag_Unusual`. Each outlier is
#'     unusual because `novelty_alpha <= group_screen_alpha` is required. `Top_Distance_Variable`
#'     and `Top_Distance_Share` name the variable that contributes most to
#'     the distance.}
#'   \item{Does the cohort as a whole differ from training?}{
#'     `ProjectionFit$cohort_shift` has one row per test (Test, Question,
#'     Statistic, StatisticName, Expected, P, EffectSize, EffectName,
#'     NoShiftLow, NoShiftHigh): a one-sided rank test that
#'     projected distances are larger (statistic = probability that a
#'     projected person is farther than a training person; 0.5 = no shift), a
#'     Kolmogorov-Smirnov test of the distance distribution, a binomial test
#'     of the share with `NoveltyP <= group_screen_alpha`, and Monte Carlo
#'     two-sample chi-square tests of node occupancy and cluster prevalence.
#'     Both cohorts' counts are estimates. Cluster prevalence inference is
#'     approximate because the clusters were learned from training; interpret
#'     its divergence first. Effects are probability of superiority (ties
#'     weighted one half), KS D, excess unusual share, and node/cluster
#'     Jensen--Shannon divergence. Cross-fit distance rows include the
#'     descriptive min/max fold-versus-remainder effects; these are dependent
#'     folds, not independent experiments or confidence intervals. Other
#'     references have no matched benchmark. `ProjectionFit$cohort_verdict`
#'     and the printed message lead with effects rather than P-values.}
#'   \item{Do unusual people form a new group?}{People with
#'     `NoveltyP <= group_screen_alpha` are `Flag_Unusual`. For each map node
#'     and its neighbours, a one-sided binomial test compares the number of
#'     unusual projected people with that neighbourhood's own training rate
#'     (shrunk toward chance with ten pseudo-people, so no neighbourhood has
#'     an expected rate of zero);
#'     neighbourhoods significant at Holm-adjusted P < 0.05 are merged only
#'     through adjacent significant centre nodes. A group is a `Candidate`
#'     when it has at least `novel_group_min_n` unusual members (default 10).
#'     `Spread` is descriptive mean pairwise distance; no coherence veto is used.}
#' }
#' `NoveltyGroups` contains `groups` (Group, Nodes, N, Members row IDs,
#' ShareOfUnusual, Clusters, NearestCluster, Spread, MeanZ,
#' TrainingClusterMeanZ, DifferenceZ, Candidate, Label), `neighbourhood_tests`,
#' `overall_excess`, a one-line `verdict`, and `screen_sensitivity`.
#' `screen_sensitivity` reports `group_screen_alpha`, `CandidateN`, `MemberN`
#' (unique people), and `Members` at 0.01, 0.05 and 0.10, skipping levels below
#' `novelty_alpha`, with no refits. Removed `novelty_permutations` errors;
#' `CoherenceP` and `ReferenceSpread` are no longer returned. If no finite
#' training cluster profile exists (for example an unlabelled SOM density map),
#' nearest-cluster and profile-difference metadata are NA; this does not veto
#' a candidate or stop screening.
#'
#' Per-person `FitClass` has levels Good fit, Uncertain membership (membership
#' probability below `clear_membership_threshold`: between known clusters),
#' Outlier, and Member of candidate new group, in increasing precedence.
#' Membership probability is not used to judge novelty: a Gaussian mixture
#' gives a confident label even to someone far from every cluster. Soft models
#' judge clarity using max(SoftProb_*); hard models use max_prob. Hard-label
#' SOM pipelines (K-means, hierarchical, HDBSCAN) have no membership
#' probability and use Good fit, Outlier and Member of candidate new group.
#'
#' `ProbFit$individual` is full length and contains the assigned `Cluster`,
#' `SOM_Node`, node-derived `prob_*`, `max_prob`, `node_prob_assigned`,
#' and `prob_assigned` (the probability of the reported numbered `Cluster`,
#' using its `SoftProb_*` for soft assignments),
#' `uncertainty`, the hard/soft assignment columns (`Cluster_Hard`,
#' `Cluster_Soft`, `SoftProb_*`, `SoftEntropy`, `SoftMargin`,
#' `Flag_BoundaryParticipant`, `BoundaryReason`) and the novelty columns.
#' `ProjectionFit$individual` adds `SOM_Distance`, `SOMDist_percentile_train`,
#' `Flag_OutsideTrainingRange` and `Flag_Unusual`.
#'
#' `ProjectionFit$summary` is a metric/value table for cohort size,
#' completeness, training and projected distance summaries,
#' `phenotype_drift_index`, `outlier_n`, `outlier_share`, `unusual_share`,
#' `expected_unusual_share`, `cluster_occupancy_js_divergence` and
#' `node_occupancy_js_divergence` (Jensen--Shannon divergences; 0 = identical), `one_person_node_share` and
#' `rough_expected_rate_unfamiliar_profiles` (training share on one-person
#' nodes; descriptive only). `ProjectionFit$by_cluster` summarizes distance,
#' probability, outlier, unusual, new-group and uncertain shares by cluster.
#' `ProjectionFit$out_of_support` records variables with projected values
#' beyond the observed training range; these produce a warning but complete
#' cases are still mapped.
#'
#' `ProjectionFit$variable_drift` includes `proj_median_sq_residual` and
#' `train_median_sq_residual` (per-variable median squared residuals) and
#' `median_sq_residual_ratio` (projected divided by reference median).
#' `ProjectionFit$policy$residual_reference` identifies the residual source,
#' and `policy$no_shift_benchmark` states whether matched fold effects exist.
#'
#' `ProjectionFit$policy` records the novelty and probability settings.
#' `by_cluster$mean_probability` and probability plots describe the reported
#' Cluster; node probabilities remain separately available. Circular and Line
#' widgets accept tibbles as well as data frames. Projection widget creation
#' preserves the caller's random stream, including an initially absent seed.
#' `ProjectionFit$plots` contains projected-distance, QQ, novelty p-value
#' histogram (flat when the cohort resembles training), unusual share by
#' cluster, frozen-grid and fit-class views. `ProbFit$plots$individual_ProbAssignedDensity`
#' uses a 0--1 density when assignment probabilities vary; when they are
#' essentially constant, it uses an explicit spike/rug display instead of an
#' uninformative empty density.
#' @examples
#' \donttest{
#' data("SimulatedPhenotypeData")
#' df_Training <- dplyr::filter(SimulatedPhenotypeData, .data$Cohort == "Training")
#' df_New <- dplyr::filter(SimulatedPhenotypeData, .data$Cohort == "Projection")
#' model <- CreateClusterModel_KMeans(
#'   df_Training, paste0("Var", 1:6), method = "finalize", final_k = 3
#' )
#' projected <- ProjectCluster(model, df_New)
#' projected$ProjectionFit$summary
#' }
#' @export
ProjectCluster <- function(object, data, ...) {
  UseMethod("ProjectCluster")
}

#' @export
ProjectCluster.default <- function(object, data, new_df = lifecycle::deprecated(), ...) {
  if (lifecycle::is_present(new_df)) {
    lifecycle::deprecate_warn("21.18.0", "ProjectCluster(new_df)", "ProjectCluster(data)")
    data <- new_df
  }

  stop(
    "object is not a supported finalized clustering model. Expected a Pipeline_* object returned by CreateClusterModel_*().",
    call. = FALSE
  )
}
