#' Project cases through a fitted clustering model
#'
#' @description Projects `data` through the frozen preprocessing, reduction,
#' and clustering layers stored in `object`. Dispatch is determined by the
#' fitted model's `Pipeline_*` class; callers do not select a method-specific
#' projector.
#'
#' @param object A finalized object returned by `CreateClusterModel_*()`.
#' @param data New data to project into the frozen cluster structure.
#' @param novel_group_min_n Minimum unusual people in a group for it to be a
#'   candidate new phenotype (default 10).
#' @param ... Method-specific projection options. SOM + Mclust accepts its
#'   documented novelty controls; membership uses frozen model settings.
#'   Unknown arguments error;
#'   removed aliases are unsupported.
#' @return A method-specific projection result with the common `ProjectionFit`
#'   contract. Projected node probabilities, probability plots and groups are
#'   in ProjectionFit. DataWithClusters is the only person-level table and
#'   retains every input row and all mapping diagnostics. There is no
#'   ProjectionFit$individual duplicate. ProjectionFit$summary is retained.
#'   id_var retains the model's identifier for probability exports.
#'
#' @section Reading projection plots:
#' Cluster plots have short titles without subtitles or captions. In the
#' unusual-by-cluster plot, bars show the share below group_screen_alpha; the
#' dashed line is its attainable chance share. The NoveltyP histogram is roughly
#' flat for a cohort resembling training, with a spike near zero for unusually
#' large scores; its dashed horizontal line is the uniform expected bin count
#' and the red vertical line the group-screen threshold. SOM people are jittered
#' inside their best-matching nodes. Density curves are omitted when probabilities
#' are nearly constant. Structure-map point sizes encode boundary proximity.
#'
#' @section Round 10 diagnostic tables:
#' Diagnostic and group-table columns use PascalCase, including ProjMeanSqResidual,
#' TrainMeanSqResidual, MedianSqResidualRatio, SqResidualRatio, ShareOfExcess,
#' MeanProbability, N, and GroupScreenAlpha. Table keys such as variable_drift,
#' by_cluster and cohort_shift stay unchanged. Person-level names such as
#' SoftProb_* and user identifiers retain their established spellings.
#' variable_drift retains Variable and Label. Labels and Top_Distance_Label
#' come from training metadata even when projected columns carry no labels.
#' Boundary grids use Margin, Entropy and BoundaryPct (a 0-1 share).
#' DataWithClusters has reset row names and omits .row_id when the model has
#' id_var; residual tables retain both internal keys and the supplied identifier.
#' Generated SOM_Node and observed counts are integer; expected counts and
#' shares remain numeric. Projection SOM_Distance is the frozen-map distance;
#' training keeps SOM_Distance_CrossFit and SOM_Distance_Training instead.
#'
#' @section SOM + Mclust novelty: three questions, answered separately:
#' \describe{
#'   \item{Is this person outside the training data?}{Each projected person's
#'     distance to their best-matching node is compared with the training
#'     people's distances (cross-fitted). `NoveltyP` is the
#'     cross-fitted empirical novelty p-value (conformal-style),
#'     (1 + training people at least as far) / (n + 1),
#'     interpreted using held-out calibration rather than an exact finite-sample
#'     guarantee for the final full-data map. `NoveltyQ` is its
#'     Benjamini-Hochberg adjustment across the projected cohort, for information
#'     only. DistanceFit separates Typical (NoveltyP > unusual_alpha),
#'     Unusual (outlier_alpha < NoveltyP <= unusual_alpha), and Outlier
#'     (NoveltyP <= outlier_alpha); defaults are 0.01 and 0.001 respectively.
#'     When an alpha is below 1 / (n_ref + 1), its rule uses the minimum-p
#'     tail: farther than every cross-fitted reference distance in projection.
#'     A message and Specification$projection$distance_fit record this fallback.
#'     Training uses held-out training ranks and records its rule under
#'     Specification$distance_fit. Membership is Clear or Uncertain according
#'     to the saved boundary flag; probability-free SOM workflows use Not assessed.
#'     DistanceFit and Membership are NA only for unmapped people.
#'     Flag_Outlier follows the distance rule. Flag_Unusual remains the
#'     group-screen indicator, not the Unusual distance label. Top_Distance_Variable
#'     and `Top_Distance_Share` name the variable that contributes most to
#'     the distance.}
#'   \item{Does the cohort as a whole differ from training?}{
#'     `ProjectionFit$cohort_shift` has one row per test (Test, Question,
#'     Statistic, StatisticName, Expected, P, EffectSize, EffectName,
#'     NoShiftLow, NoShiftHigh, NoShiftMedian, WithinNoShift, Reference): a one-sided rank test that
#'     projected distances are larger (statistic = probability that a
#'     projected person is farther than a training person; 0.5 = no shift), a
#'     Kolmogorov-Smirnov test of the distance distribution, a beta-binomial test
#'     of the share with `NoveltyP <= group_screen_alpha`, and Monte Carlo
#'     two-sample chi-square testing of node occupancy. Both cohorts' counts
#'     are estimates. Cluster prevalence has no valid P value because the
#'     clusters were learned from training: P is NA, and its chi-square statistic,
#'     effect and range are descriptive only. Effects are probability of superiority (ties
#'     weighted one half), KS D, excess unusual share, and node/cluster
#'     Jensen--Shannon divergence. EffectName distinguishes Node occupancy
#'     (Jensen-Shannon divergence) from Cluster prevalence (Jensen-Shannon
#'     divergence), including their summary row labels. All five rows include size-matched ranges;
#'     distance and occupancy effects use replacement samples. NoShiftLow and
#'     NoShiftHigh are 2.5th/97.5th percentiles for distance superiority and
#'     unusual-share excess; KS D and divergences use zero/95th percentile.
#'     NoShiftMedian is the resampled median, and WithinNoShift is inclusive
#'     range membership, except cluster prevalence has WithinNoShift = NA:
#'     its range excludes map and mixture training uncertainty and is too narrow.
#'     Reference identifies cross-fitting or the training count source.
#'     Ranges exclude map-training uncertainty. Fold tables are diagnostics only.
#'     For unusual share, let k = floor(group_screen_alpha * (n + 1)) for n
#'     reference people. Predictive draws use a Beta(k, n + 1 - k) rate then a
#'     binomial count; the excess test uses the matching upper tail. When k = 0,
#'     the limiting rate is zero: P = 1 for no unusual people and P = 0 otherwise.
#'     Models without cross-fitted distances must be refitted before projection.
#'     The printed verdict leads with people, then effects and their ranges;
#'     valid inferential p-values remain in the table, with NA for cluster prevalence.}
#'   \item{Do unusual people form a new group?}{People with
#'     `NoveltyP <= group_screen_alpha` are `Flag_Unusual`. For each map node
#'     the neighbourhood consists of other nodes within 1.01 map units
#'     (Euclidean centre distance, excluding the centre itself). A one-sided
#'     beta-binomial test compares the number of
#'     unusual projected people with that neighbourhood's own training rate
#'     (beta shapes are training unusual count + 10 * chance rate and training
#'     non-unusual count + 10 * (1 - chance rate), allowing training-rate uncertainty);
#'     neighbourhoods significant at Holm-adjusted P < 0.05 are merged only
#'     through adjacent significant centre nodes. Each unusual person belongs to
#'     one group: lowest covering significant neighbourhood Holm P, then lowest
#'     group number. Minimum size is applied after ownership, without reassigning
#'     people from undersized groups. Qualifying groups must recur across
#'     novel_group_min_screens levels; overlap is the intersection divided by the
#'     smaller group's size. Spread remains descriptive.}
#' }
#' NoveltyGroups$groups reports selected-screen groups, including non-candidates.
#' Clusters lists members' reported Cluster values; NodeClusters retains node
#' labels. ScreensSupported lists qualifying matching screen levels and NScreens
#' counts them. Candidate requires qualification at the selected level and enough
#' screens. Non-recurring groups are labelled by screen count; undersized groups
#' retain a below-minimum-size label. Empty groups are omitted.
#' screen_sensitivity retains qualifying CandidateN/MemberN/Members and adds
#' RecurringCandidateN/RecurringMemberN/RecurringMembers. Levels are 0.01, 0.05,
#' 0.10 plus group_screen_alpha, independently of the person-fit thresholds. Insufficient
#' levels yield no candidates and an explanatory message.
#' The novelty verdict leads with recurring member count and percent of complete
#' people, then group count; summary adds NewGroupMemberN and NewGroupMemberShare.
#'
#' FitClass has the following priority, highest first: Not mapped (incomplete
#' data), Member of candidate new group, Outlier, Unusual profile, Uncertain membership, Good fit.
#' Good fit means Typical distance and Clear membership (or Not assessed).
#' Uncertain membership means Typical distance and Flag_BoundaryParticipant is TRUE. Probability-free
#' SOM workflows omit Uncertain membership. An outlier inside a candidate group
#' is labelled as a group member: count outliers with Flag_Outlier, not FitClass.
#'
#' ProjectionFit$fit_table cross-tabulates DistanceFit (Typical, Unusual,
#' Outlier, Not mapped, and Total) against Membership (Clear, Uncertain, Not assessed),
#' plus row and column Total. Unmapped counts appear in the Not mapped row's
#' Not assessed cell for this aggregate table only; person Membership stays NA.
#' The grand total is input size; membership summary shares exclude unmapped people.
#'
#' NoveltyP is a cross-fitted empirical novelty p-value (conformal-style) for
#' the null hypothesis that
#' this person comes from the same population as training:
#' (1 + count of cross-fitted training distances at least as large) / (n_ref + 1).
#' Its intended null calibration is uniform, up to discrete resolution and
#' conservative ties; nominal tail shares require empirical checking in
#' same-population people. This is one test per person with no multiplicity correction.
#' The smallest projected value is 1 / (n_ref + 1). Cross-fitting calibrates
#' against held-out maps, rather than giving an exact exchangeability guarantee
#' for a final full-training map. Training ranks exclude the person's own
#' distance and have resolution 1 / n_ref; default training tail labels are
#' therefore rank-calibrated, not independent validation results.
#'
#' DataWithClusters is the only projected person table, retaining input rows,
#' identifiers and covariates together with SOM_Node, SOM_Distance, NodeCluster,
#' distance percentiles, probabilities, flags and FitClass. Projected node
#' diagnostics and plots remain under ProjectionFit; ModelInfo_SOM and
#' ModelInfo_MClust are retained.
#'
#' `ProjectionFit$summary` is a one-page snapshot with columns Metric (plain
#' label), Value (character; probabilities and percentiles have three decimals,
#' percentages one decimal), N (integer count when
#' relevant), OutOf (integer denominator), and Note (character caveats). Rows are ordered as follows:
#' \itemize{
#' \item People projected, mapped, and not mapped (incomplete data): counts.
#' \item DistanceFit Typical/Unusual/Outlier and Membership Clear/Uncertain/Not assessed: counts and shares of mapped people.
#' \item Good fit, Member of candidate new group and Not mapped FitClass levels: share of all input people, with count and denominator.
#' \item New-group screen (NoveltyP <= group_screen_alpha), beyond training, and new-group members:
#'       counts and shares of mapped people, including overlapping flags. The screen Note explains that it is only for groups and about 5% are expected by chance at the default alpha.
#' \item Candidate new groups: count of recurring candidate groups.
#' \item Median NoveltyP and median distance percentile (0-1): mapped people.
#' \item Cohort shift: one row per effect, preserving the full verdict text and
#'       the cluster-prevalence caveats in Note. Value contains only the effect
#'       and no-shift range; the full text also remains in cohort_verdict. Occupancy and prevalence labels include
#'       their distinct EffectName values.
#' \item Excess residual contribution 1-3: variables with the largest
#'       ShareOfExcess and their percentage contributions. When the total
#'       ExcessSqResidual over variables is zero or negative, these are replaced
#'       by Value = none in row 1 and NA in rows 2-3, retaining all three row labels. Missing residual
#'       references remain unavailable rather than being interpreted as no drift.
#' \item Each numbered cluster's projected share followed by its training
#'       share, with counts and mapped denominators.
#' }
#' Unavailable diagnostics are NA, including cohort diagnostics when nobody
#' maps. Counts of mapped and unmapped people remain available. Singleton and
#' two-person cohorts are supported; cohort inference and groups are uninformative.
#' `ProjectionFit$by_cluster` summarizes distance, probability, outlier,
#' unusual, new-group and uncertain shares by the reported numbered cluster.
#' `ProjectionFit$out_of_support` records variables with projected values
#' beyond the observed training range; these produce a warning but complete
#' cases are still mapped. For shareable models, exported bounds describe an
#' envelope of pooled group means rather than exact individual extrema; the
#' range policy is recorded by ShareableClusterModel().
#'
#' Soft assignment always uses saved soft_n_nodes, soft_kernel, soft_bandwidth
#' and boundary thresholds. Gaussian bandwidth is never estimated from projected
#' people; missing legacy bandwidth is recovered from training where possible.
#' Novelty distances, p-values, outliers, node occupancy and group membership use
#' the nearest node and are independent of soft assignment settings. Cluster-
#' stratified outputs always use the reported Cluster.
#'
#' SoftEntropy is entropy normalized to 0-1; SoftMargin is largest minus second
#' largest soft probability. Flag_BoundaryParticipant is margin below, or entropy
#' above, the saved thresholds; BoundaryReason records which condition holds.
#' These fields, MembershipProbability and SoftProb_* persist in training and
#' projected DataWithClusters, including outliers and group
#' members. Unmapped result values are NA and FitClass is Not mapped (incomplete
#' data). Hard mixture assignment still uses soft
#' boundary flags for uncertainty; probability-free workflows do not assign
#' Uncertain membership, but retain all six shared FitClass factor levels.
#' ProjectionFit exposes projected boundary_summary (BoundaryReason,
#' N, Share) and boundary_threshold_grid (Margin, Entropy, BoundaryPct). The grid
#' keeps its 15 rows/order and appends the saved threshold pair only if absent.
#' BoundaryPct and Share are 0-1 shares; percentages are display formatting only.
#' by_cluster adds boundary_share, mean_entropy, median_entropy, mean_margin and
#' median_margin. summary adds these metrics with training_ and projected_
#' prefixes. Undefined probability diagnostics stay NA.
#'
#' `ProjectionFit$variable_drift` includes `ProjMedianSqResidual` and
#' `TrainMedianSqResidual` (per-variable median squared residuals) and
#' `MedianSqResidualRatio` (projected divided by reference median), leading
#' ratios and sorted descending. Zero training medians yield NA, sorted last.
#' Drift plots lead with the median; mean columns remain available.
#' `ProjectionFit$policy$residual_reference` identifies the residual source,
#' and `policy$no_shift_benchmark` describes conditional size-matched resampling.
#'
#' `ProjectionFit$policy` records the novelty and probability settings.
#' `by_cluster$MeanProbability` and probability plots describe the reported
#' Cluster; node probabilities remain separately available. Circular and Line
#' widgets accept tibbles as well as data frames. Projection widget creation
#' preserves the caller's random stream, including an initially absent seed.
#' `ProjectionFit$plots` contains projected-distance, QQ, novelty p-value
#' histogram (flat when the cohort resembles training), unusual share by
#' cluster, frozen-grid and fit-class views. `ProjectionFit$plots$individual_ProbAssignedDensity`
#' uses a 0--1 density when assignment probabilities vary; when they are
#' essentially constant, it uses an explicit spike/rug display instead of an
#' uninformative empty density.
#' @inheritSection CreateClusterModel_SOM_MClust SOM person-level columns
#' @section Missing data and small projected cohorts:
#' Any missing or non-finite clustering value prevents mapping. Non-finite
#' values generate a warning naming affected columns and are treated as missing
#' before scaling/mapping. Original input values remain in DataWithClusters.
#' Every exported person table, including residuals, retains all input rows,
#' .row_id and the supplied ID. If no person maps, a full result is returned
#' with unavailable cohort/group results and a message. A single person is
#' allowed, but cohort tests, ranges and groups are uninformative for very
#' small cohorts. Models without cross-fitted distances require a refit.
#'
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
#' @inheritSection cluster-native-output Native output scheme
#' @inheritSection cluster-native-output In-sample novelty screen
#' @export
#' @param vars_cluster NULL uses training variable names. An unnamed character
#'   vector supplies data column names in training order. A named vector maps
#'   model variable names to data columns; unspecified variables retain their
#'   training names. Absent columns are detected automatically. Mapping is saved
#'   in Specification$projection$vars_cluster. Model-named scoring columns in
#'   the result contain the mapped values, including when names are swapped.
#' @param min_observed Minimum proportion of model variables observed per person
#'   (default 0.5). At least two variables are also required. People below either
#'   threshold remain `Not mapped (incomplete data)`.
#' @param missing_variables Deprecated in 21.38.0. Retained for one version;
#'   supplying it emits a message and does not change automatic masking.
#' @param mask_recovery_threshold Per-cluster reference recall required for
#'   recovery (default 0.8). Failed clusters set `Flag_UnreliableCluster`.
#' @section Projecting without variables:
#' Missing columns and person-level NAs are masked automatically. Each distinct
#' missingness pattern is calibrated once, including patterns with few people.
#' Scaling always comes from training, and original cluster numbers are retained.
#' Missing every column errors; missing more than half warns. Present columns
#' with incompatible types or categories error.
#'
#' Gaussian mixtures on people and latent class models use exact marginals.
#' SOM, k-means, hierarchical and PAM restrict frozen prototypes to observed
#' variables. HDBSCAN uses its frozen nearest-core approximation. PCA/MCA use
#' least-squares coordinates; this weakest case warns because the remaining
#' variables must capture the components. Rank-deficient loadings use the
#' minimum-norm solution. Assignment with NAs assumes values are missing at
#' random given the observed variables; it does not impute missing values.
#'
#' Calibration uses, in order, a valid exact reference prepared by
#' [PrepareMaskedProjection()], training rows with stored frozen fold scorers,
#' then the synthetic reference. No projection or calibration refits an engine.
#' Older full models without fold scorers use synthetic calibration. Older
#' shareable models without synthetic summaries must be re-exported.
#'
#' Synthetic numeric references are Gaussian within clusters or pooled SOM node
#' groups on the training z-scale (or saved input coordinate scale). Categorical
#' references use class-conditional item probabilities. Gower draws variables
#' independently conditional on cluster. HDBSCAN noise uses overall training
#' means and covariance. These are distributional approximations, not external
#' validation or a finite-sample conformal guarantee. Categorical novelty tails
#' are conservatively anchored to exported full-variable held-out quantiles,
#' scaled by the observed-variable proportion; this correction is recorded in
#' the cached reference's `categorical_tail_transport`. Synthetic recovery compares
#' masked labels with full-variable projected labels; its separate synthetic
#' baseline compares generating labels with full-variable assignments.
#'
#' `ProjectionFit$mask_check` reports mean ARI and cluster recovery, with
#' `calibration_source` (`prepared`, `training_rows` or `synthetic`). Multiple
#' patterns retain separate checks and use an equally weighted mean ARI across
#' distinct calibratable patterns. [PlotMaskRecovery()] displays their recovery.
#' `ProjectionFit$missingness$patterns` reports counts, percentages, recovery and
#' sources. Cohort diagnostics compare compatible patterns and report their own
#' N; structure uses pairwise-complete correlations on variables meeting cohort
#' coverage. Its interpretation can change when the retained variables change.
#'
#' When masking occurs, `DataWithClusters` adds `VariablesUsed`,
#' `MissingVariables` (semicolon separated), `MaskRecall`, and
#' `Flag_UnreliableCluster`. Complete people retain the existing unmasked rule.
#' Without missing columns or NAs, existing person-level columns are unchanged.
#' Returned projections cache aggregate calibration for reuse and serialization.
#' @section Empirical novelty calibration:
#' NoveltyP is a **cross-fitted empirical novelty p-value (conformal-style)**.
#' Reference distances come from maps trained without each person, while
#' projected people are scored on the final full-data map. Split-conformal
#' finite-sample validity is not guaranteed; calibration is empirical. The
#' default is five balanced folds (`crossfit_folds` at fitting, recorded in
#' `Specification$crossfit`): SOM maps are refitted within folds using the
#' selected grid size, topology and epochs. Full-data preprocessing is held
#' fixed; it is not re-estimated within folds. Grid selection and the mixture
#' are not refitted within folds. See [CheckNoveltyCalibration()] and
#' [PlotNoveltyCalibration()] for held-out, same-population checks. The
#' inclusive tie rule and finite-rank resolution described above still apply.
#'
#' @section Person and cohort-contextual classification:
#' `DataWithClusters$FitClass_Person` depends on each person's data and the
#' frozen model, with priority: Not mapped, Outlier, Unusual profile, Uncertain
#' membership, Good fit. It uses the same resolved distance thresholds and
#' boundary rule as FitClass, without candidate-group membership. `FitClass`
#' remains cohort-contextual: its candidate-group level depends on who else
#' is projected and takes precedence over the other mapped-person labels.
#' Its existing six levels, including Not mapped (incomplete data), are retained.
#'
#' @section Reporting p-values and no-shift ranges:
#' `ProjectionFit$cohort_shift` adds `PResolution` and `NResamples`, without
#' changing P. Distance shift uses a one-sided asymptotic Wilcoxon test
#' (`exact = FALSE`); distance distribution uses [stats::ks.test()] with its
#' default exact/asymptotic selection. Unusual-share excess uses an analytic
#' beta-binomial upper tail. Node occupancy uses a fixed-margin, two-sample
#' chi-square Monte Carlo test, default 2000 replicates. Marker structure uses
#' rank-network label permutations (default 2000), with a plus-one numerator
#' and denominator. Monte Carlo/permutation resolution is `1 / (B + 1)`;
#' non-resampled tests have NA resolution/count. Cluster prevalence has no
#' valid P and both fields are NA. Degenerate occupancy tests that need no
#' simulation also have NA resolution/count. [FormatProjectionP()] formats
#' values at their resolution as `< resolution`, and analytic zeros as
#' `< 1e-16`, without changing stored numbers.
#'
#' `Specification$projection$no_shift` records the actual settings. The five
#' distance/occupancy ranges default to 500 resamples. Each draw independently
#' samples with replacement from the training reference, at training size n
#' and mapped projection size m. Distance values are cross-fitted distances;
#' node and cluster assignments come from the final full-data model. The
#' unusual-share range instead uses the beta-binomial predictive construction
#' above. Quantiles use R type 7: distance superiority and unusual-share
#' excess use 2.5th/97.5th percentiles; KS D and occupancy divergences use
#' zero/95th percentile; medians use the 50th percentile. No preprocessing,
#' maps or mixtures are refitted. Marker structure uses a separate procedure:
#' default 200 random splits without replacement of full-model training
#' z-scores, in the comparison size ratio with each part at least two people,
#' with zero/95th percentile bounds and the median of the split maxima.
#' A range and a test's P can disagree because they use different reference
#' procedures and answer different questions. No-shift ranges describe sampling
#' variability; they are not practical-equivalence margins.
#'
#' @section Candidate-group settings and profiles:
#' `Specification$projection$novel_group` records the map radius, centre
#' exclusion, screening levels, ten-pseudo-person beta-binomial prior,
#' adjustment, merging, ownership, recurrence and minimum-size rules. Holm
#' adjustment covers all map-node neighbourhood tests separately at each
#' screening level, using adjusted P < 0.05. Levels are the unique sorted
#' union of 0.01, 0.05, 0.10 and group_screen_alpha. The default recurrence
#' requires qualifying groups in at least two levels (including the group's
#' own screen), with intersection divided by smaller membership at least 0.5.
#' The default minimum of 10 is a configurable pragmatic safeguard against
#' tiny groups; it has no calibrated power or error-rate guarantee.
#' People above unusual_alpha but at or below group_screen_alpha can be group
#' members, so the share of new-group members can exceed the distance-flagged
#' share. `ProjectionFit$groups$groups` includes N, Nodes, MeanZ and MedianZ
#' (the marker-wise median z-profile of members) for coherence review.
#' Elapsed projection seconds are recorded in `Specification$timing`.
ProjectCluster <- function(object, data, ..., vars_cluster = NULL, min_observed = 0.5) {
  supplied <- names(match.call(expand.dots = FALSE)$...)
  if ("novelty_alpha" %in% supplied) stop("novelty_alpha was removed; use unusual_alpha and outlier_alpha.", call. = FALSE)
  retired <- intersect(supplied, c("high_quantile", "high_distance_quantile", "high_dist_quantile",
    "far_distance_quantile", "low_prob_threshold", "confidence_threshold"))
  if (length(retired)) stop(paste(retired, collapse = ", "), " was removed; use unusual_alpha/outlier_alpha and the saved boundary thresholds.", call. = FALSE)
  method <- NULL
  for (class_name in class(object)) {
    method <- utils::getS3method("ProjectCluster", class_name, optional = TRUE)
    if (!is.null(method)) break
  }
  if (!is.null(method)) {
    supplied <- names(match.call(expand.dots = FALSE)$...)
    unknown <- setdiff(supplied, names(formals(method)))
    if (length(unknown)) stop("unused argument(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  UseMethod("ProjectCluster")
}

#' @export
ProjectCluster.default <- function(object, data, seed = 23492L, ...) {
  .ProjectClusterNoExtraArgs(...)

  stop(
    "object is not a supported finalized clustering model. Expected a Pipeline_* object returned by CreateClusterModel_*().",
    call. = FALSE
  )
}

# Methods take `...` to match the generic; any extra argument is a typo or a
# retired option, so stop rather than silently ignore it.
.ProjectClusterNoExtraArgs <- function(...) {
  # ...names()/...length() read the call without evaluating the arguments
  if (...length()) {
    extra <- ...names()
    if (is.null(extra)) extra <- rep("", ...length())
    extra[extra == ""] <- "<unnamed>"
    stop("unused argument(s): ", paste(extra, collapse = ", "), call. = FALSE)
  }
  invisible(NULL)
}
