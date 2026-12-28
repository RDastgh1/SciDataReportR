# Changelog

## SciDataReportR 23.1.0

## SciDataReportR 23.0.0

- Association heatmaps share a white background, angled labels and
  consistent legends.
  [`PlotAnovaRelationshipsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnovaRelationshipsMatrix.md)
  now follows the input row order from top to bottom and uses the same
  significance symbols and effect-size colors as
  [`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md).

- `SimulatedLongitudinalData` and `SimulatedLongitudinalVariableTypes`
  provide fictional repeated visits and a codebook for teaching
  longitudinal analysis.

- [`Survival_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/Survival_Analyze.md)
  replaces
  [`MakeCoxRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md).
  Existing calls still work. Use `method = "kaplan_meier"` for overall
  or group curves and `log_rank = TRUE` to compare groups.
  [`Survival_Plot()`](https://rdastgh1.github.io/SciDataReportR/reference/Survival_Plot.md)
  draws the curves or the Cox hazard ratios from the saved results.

- [`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md)
  now labels hazard ratios correctly. Mixed plots identify hazard ratios
  and odds ratios beside the outcome labels.

- Read `fit$Diagnostics` directly. `AnalysisDiagnostics()` has been
  removed. The coverage table still supports column access. Try
  `fit$Diagnostics$Overview` and `fit$Diagnostics$ExcludedRows` to check
  which observations contributed.

- [`FitLongitudinalMixedModels()`](https://rdastgh1.github.io/SciDataReportR/reference/FitLongitudinalMixedModels.md)
  replaces
  [`AnalyzeLongitudinalFeatures()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md).
  Existing calls still work. The results identify coefficient t-tests
  and Type III F-tests. Estimation and testing defaults are unchanged.

- Use `Dataset_Compare()$Plots` in place of `Dataset_PlotComparison()`.
  Set `interactive = TRUE` for Plotly figures. Differential abundance
  results include `$Plot` and `$Plots`. Use `plot(fit, contrast = ...)`
  to customize a contrast in place of `DifferentialAbundance_Plot()`.

- `FitFeatureRegressions()`, `CompareAnalysisResults()` and
  `ReplaceMissingCode()` have been removed. Use
  [`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)
  with `Standardization = "predictor"`,
  `standardization_sample = "model_complete"` and
  `fdr_scope = "per_outcome"` for separate continuous models. Compare
  matched estimates on the same scale.
  [`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
  handles missing codes and applies the other recoding instructions in
  the codebook.

- `Winsorize(ReturnDetailed = TRUE)` reports the limits, number of
  changes and original and capped values by row. The default still
  returns a vector.

- `DeriveFreesurferVolumes()` moved to BHP Utilities. Load that
  project’s utilities before calling the function and remove the
  `SciDataReportR::` prefix from old calls. The returned columns and
  derivation log are unchanged.

- [`MScore_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/MScore_Project.md)
  reuses fitted medians and MADs.
  [`MCA_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/MCA_Project.md)
  scores new observations on the original dimensions. Refit earlier MCA
  objects to record their category mappings.

- [`FreezeTableHeader()`](https://rdastgh1.github.io/SciDataReportR/reference/FreezeTableHeader.md)
  keeps comparison headers visible when scrolling a Quarto HTML page.
  Passing `height` creates a separate scroll box.

- Getting started compares PCA loadings before and after varimax
  rotation in all 333 participants. Use `PCA$Lollipop` to see which
  biomarkers load together and `PCA$LoadingTable` for the exact values.

- [`PlotEmbedding()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotEmbedding.md)
  uses SciDataReportR colors for categorical groups and retains a
  continuous scale for numeric measurements.

- [`PlotZScore()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotZScore.md)
  omits the generic x-axis title. `RemoveXAxisLabels` controls whether
  the individual variable labels appear.

- Getting started now includes an editable Excel codebook, interactive
  biomarker profiles and analysis of PCA scores. The comparison vignette
  shows which tests run with and without covariates.

- If you used a codebook with numeric codes stored as factors, recheck
  the original values and counts before rerunning your analysis.
  [`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
  now reads the values printed on the factor. Previously it could use
  their positions in the list of levels. Conversions that introduce
  unexplained missing values now follow `on_error`.

- [`Codebook_CreateTemplate()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_CreateTemplate.md)
  keeps the original codes for labelled responses even if no one
  selected one of the options. Regenerate or check the mappings in older
  templates against the original data.

- The Quarto EDA template displays the continuous summary and group
  comparison as tables. Existing copies of the template are unchanged.

- `SampleVariableTypes` adds `MarkerGroup` for coloring the PCA
  loadings. The original `Subcategory` values are unchanged.

- PlotVolcanoEffects() compares the second observed factor level with
  the first regardless of session contrasts. Recheck older analyses with
  nonalphabetical levels or custom contrasts. Confounded effects are
  flagged.

- PlotAssociations() and PlotPairwiseMiningMatrix() now follow the
  MakeComparisonTable() rule for sparse categorical data. Use CatMethod
  to choose a test and ShowBarTests in PlotAssociations() for within-bar
  tests.

- Biomarker_ScreenPerformance() accepts AnalysisSample = “common” to
  compare markers in the same observations for each outcome.

- Category colors stay consistent across subsets of the same codebook.

- PlotBlandAltman() retains all complete measurement pairs when
  unrelated columns have missing values. Confidence bands are drawn once
  per estimate.

- PlotZScore() hover text includes the group mean, standard error and
  sample size.

- IQROutliers() includes supplied IDs in point hover text. Use
  `iqr_scope = "within_group"` for separate limits by group. The default
  still uses all observations.

- PlotZScore(), PlotBetaProfile(), Plot2GroupStats() and
  PlotPValueComparisons() accept a codebook through VariableCategories.
  Use CategoryColumn to select the field that determines point colors.

- Use `PlotCategoricalDistributions(..., Output = "data")` for level
  counts and percentages. InspectCategoricalSummary() has been removed.
  PlotGroupProfiles() is now internal. Fitted models retain their
  profiles.

- PlotPairwiseMiningMatrix() counts the reference group before creating
  the contrast table to avoid vector recycling warnings.

- PlotMiningMatrix() and PlotAnovaRelationshipsMatrix() use unrounded
  ANOVA and ANCOVA p-values for multiple testing correction and
  significance symbols. Rounding could change results near a cutoff.

- Biomarker evaluation and screening keep tied risks together, flag
  unreliable models and report validation coverage by fold or bootstrap
  sample. Use id_var for repeated visits in these functions and when
  tuning penalized multivariable regression. Mediation functions can
  check the one-row-per-participant requirement using the same argument.

- Merge_SafeMerge() preserves character IDs. Explicit key parsers must
  keep distinct IDs within each source separate. GetBinaryVars() ignores
  missing values for raw data unless count_missing = TRUE.

- RCI_CreateObject() accepts visit_map for exact wide column names and
  flags projected baselines outside the fitted range.

- FitLongitudinalMixedModels() checks coverage after covariate
  exclusions. Transition summaries use the chosen visit or date order.

- Biomarker_EvaluatePerformance() uses the requested sensitivity or
  specificity and accepts raw_direction = “lower”. Numeric outcome codes
  follow numeric order. Likelihood ratio tables label the selected
  confidence level and use the same calculation as biomarker summaries.

- Older argument names remain callable with a warning. See the vignette
  “Updating older SciDataReportR scripts” for the complete list of
  changes in this release. The ps and rpart packages are now optional.

- RCI fitting and projection now share one calculation. Multi-visit fits
  use a separate regression for each follow-up. Duplicate visits and
  missing IDs stop the analysis. Previously fitted pooled models retain
  their fits.

- Closest-time merges support a time window, direction, fixed units and
  ties. Dates default to days and timestamps to seconds. Missing keys do
  not match. Equidistant records default to the earlier time. Fragmented
  records flag conflicting values and keep rows with incomplete keys
  separate.

- Normative scores preserve existing columns. Check Diagnostics for
  numeric extrapolation and categories missing from the reference
  sample.

- Set continuity_correction explicitly to compare chi-squared p-values
  across tables and matrices. Defaults are unchanged. Plot2GroupStats()
  now uses PVar for log axes and shapes as well as point labels.

- The project script and EDA report share Data/Raw and Data/Clean paths.
  The report can also be run without a codebook.

- Table examples now return their formatted tables directly. Running the
  examples during package checks no longer opens browser tabs for these
  tables.

- [`PlotFeatureGroupComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureGroupComparisons.md)
  keeps variables with identical labels in separate panels and warns
  when labels repeat.

- Cramer’s V uses the uncorrected Pearson statistic throughout. Results
  can change for
  [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
  users with DescTools installed and for two-by-two tables in
  [`PlotPairwiseMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPairwiseMiningMatrix.md).
  P-value tests are unchanged.

- Z-scores and M-scores have `Scores`, `ScoreNames` and optional
  `CombinedData` alongside the existing outputs. Duplicate names get a
  numeric suffix.
  [`ZScore_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_Project.md)
  uses fitted names unless a prefix is supplied.

- [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
  saves absolute and signed effect sizes in `$Results$effect_size` and
  `$Results$signed_effect_size`. Use `AddEffectSize` to display them and
  `SignedEffectSize = TRUE` to show direction where defined. Scripts
  that read standardized effects from `Estimate` should switch to
  `effect_size`. The estimate and confidence interval stay on the test
  scale.

- [`PlotPValueComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPValueComparisons.md)
  and
  [`Plot2GroupStats()`](https://rdastgh1.github.io/SciDataReportR/reference/Plot2GroupStats.md)
  accept a saved comparison. Plotting a subset preserves the original
  adjustment. Signed effects follow factor order and use adjusted
  contrasts when applicable. In
  [`Plot2GroupStats()`](https://rdastgh1.github.io/SciDataReportR/reference/Plot2GroupStats.md),
  `normalClust` and `impClust` select the groups. Check the factor
  levels before interpreting signs in earlier figures.

- [`CreateStatisticsTable()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateStatisticsTable.md)
  now matches p-values even when labels repeat.
  [`PlotPairwiseMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPairwiseMiningMatrix.md)
  counts each group in the fitted model.

- [`Codebook_Merge()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_Merge.md)
  and
  [`Codebook_MergeApp()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_MergeApp.md)
  combine compatible recoding rows in source order and identify
  conflicting rows. The app preview and CSV apply saved rules. Across
  sources, unresolved values use the first nonblank entry in list order.
  Use `strict = TRUE` to require resolution.

- Removed `Codebook_Combine()` and its two-version comparison output.

- Use
  [`PlotBetaProfile()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotBetaProfile.md)
  for standardized regression coefficients and
  [`PlotZScore()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotZScore.md)
  for group means. The deprecated
  [`ZScore_Plot()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  and
  [`CreateZScorePlot()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  names still work.

- [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
  now includes both ordinal tests in `Results` when
  `TreatOrdinalAs = "Both"`. Excluded ordinal variables no longer appear
  as failed comparisons.

- [`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md)
  excludes comparisons between two versions of the same ordinal
  variable. Sample sizes reflect the observations tested.

- [`PlotChiSqCovar()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotChiSqCovar.md)
  calculates Cramer’s V from the uncorrected Pearson statistic for the
  same rows as the chi-squared test. The p-value still uses the default
  continuity correction for two-by-two tables. Check
  `Results$MinExpected` for sparse cells.

- Use `variables` in PCA, MCA, PEER, UMAP and t-SNE fits and in
  [`PCA_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Project.md).
  The older `VarsToReduce` argument still works with a warning.

- PCA now uses total variance for the scree plot and automatic
  selection, retains unrotated components in variance order and skips
  rotation for a single component. Recheck analyses using truncated PCA
  or relying on component positions. Existing fitted objects are
  unchanged.

- Ordered factors use their level ranks for numerical analyses. Use
  `TreatOrdinalAs` to choose how to handle them where both
  interpretations are available. Deprecated unused MCA `scale` and
  `center` and `AutoDetectDistribution` in
  [`MakeTable1()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeTable1.md).
  For
  [`Plot2GroupStats()`](https://rdastgh1.github.io/SciDataReportR/reference/Plot2GroupStats.md),
  use `Pthresh` in place of `label_q`.

- Added examples and related help topics, including model finalization
  and projection for all 13 clustering methods.

- PCA, MCA, PEER, UMAP, t-SNE, WGCNA and feature set scoring now return
  the original data with scores appended in `$CombinedData`. Use
  `$ScoreNames` to select the new columns. Set
  `ReturnCombinedData = FALSE` to skip the combined data frame.

- Removed WGCNA_AnalyzeModuleTraits(). Use the non-grey module columns
  in fit\$EigengeneData for regression. WGCNA_PlotModuleTraitHeatmap()
  accepts a results data frame.

- Use
  [`PlotGroupHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotGroupHeatmap.md)
  and
  [`PlotGroupBoxplot()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotGroupBoxplot.md)
  for group summaries. `PlotGroupProfiles()` is internal.
  [`PlotClusterBoxplot()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  is deprecated.

- Feature set functions now start with FeatureSet\_. Use AssemblePlots()
  in place of PlotVolcanoPanels().

- Grouped related functions by topic. See the [version 22 to 23 function
  guide](https://rdastgh1.github.io/SciDataReportR/articles/argument-renaming.html#function-names-in-version-23).
  Cluster_Project() now dispatches on existing fitted cluster models.

- Use PlotInteractionEffectsMatrix(mode = “coefficients”) for numeric
  and categorical interaction tests. Specify predictor_vars and
  outcome_vars by name. The default selects simple slopes for numeric
  predictors and interaction tests for categorical or mixed predictors.

- ShareSensitivity() and FormatProjectionP() are no longer exported.

- Renamed `createBinaryMapping()` to
  [`CreateBinaryMapping()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateBinaryMapping.md).
  A named `prefer` vector can specify just the variables that need an
  override.

- Made `createFacetLabels()` internal. Continuous and categorical
  distribution plots now distinguish variables that share the same
  label.

- Made `ConfirmSOMGridStability()` internal. Use
  [`SOM_ScreenGridStability()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_ScreenGridStability.md)
  to review candidates and
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  to fit a selection.

- Renamed `ComputeModuleFeatureSetEnrichment()` to
  [`WGCNA_ComputeModuleFeatureSetEnrichment()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_ComputeModuleFeatureSetEnrichment.md).

- Removed `CompareFeatureGroups()`. Use
  [`stats::t.test()`](https://rdrr.io/r/stats/t.test.html) for a single
  independent two-group comparison.

- Removed `CompareTwoVisitChanges()`. Calculate change scores first,
  then choose the model, covariates and plots for the analysis. The two
  omics packages share
  [`PrepareVisitChanges()`](https://rdastgh1.github.io/SciDataReportR/reference/PrepareVisitChanges.md)
  for pairing and missingness audits.

- Use
  `Cluster_PlotNoveltyCalibration(object, return_data = TRUE)$CalibrationTable`
  in place of `CheckNoveltyCalibration(object)`. The default still
  returns a plot.

- Use `AssemblePlots(plots, CommonLimits = TRUE)` for shared continuous
  axes. To select scales individually, use
  e.g. `CommonLimits = c("x", "color", "size")`. Removed
  `CalculatePathwayLimits()`. Update MetabolomicsAnalyzeR and
  ProteomicsAnalyzeR before using their shared pathway scales with this
  release.

- Removed `calculate_pathway_results()`. Use
  `MetabolomicsAnalyzeR::PlotPathway_KT()` with a metabolite results
  table. The deprecated alias `CreatePathwayPlot_KT()` moved with it.

- In 22.0.1, `ProjectCluster()` uses retained SOM training scores for
  `PreZScored` structure tests and accepts the fitted Z columns alone.
  When training rows are unavailable, projection warns and skips the
  permutation test. Exported networks remain available for descriptive
  comparisons.

- `PrepNumericData()` and `PlotClusterDiagnostic()` are now internal.
  Correlation preprocessing reports unknown columns and stops on
  nonnumeric text.

- `UpdateDataDictionary()` and `ReValueFactors()` are retired. Use
  `Codebook_Update(data, codebook, RemoveMissing = FALSE)` and
  [`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md).
  Check return names and recode delimiters when migrating.
  `SOMMapSupport()` is retired. Review model support in the fit table.

- Deprecated synonyms remain callable. See
  [`help("SciDataReportR-deprecated")`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  for replacements. The Quarto templates use the current names.

- [`InsertValues()`](https://rdastgh1.github.io/SciDataReportR/reference/GeneralUtilities.md)
  inserts the supplied values once at the first matching position.

- Multivariable regression tables now match coefficients by model-matrix
  assignment. BH includes all testable coefficients across outcomes and
  covariates. Compact tables identify the first contrast and display the
  selected p-value.

- Volcano, feature regression, longitudinal and enrichment outputs keep
  BH in FDR fields. Use `AdjustedPValue` for the requested method,
  including `"none"`. Enrichment selection uses that method. Volcano
  tables distinguish `RawSignificant`, `FDRSignificant` and the selected
  `Significant`.

- Mining matrices exclude unrequested mirrored pairs from correction.
  Comparison, mining, ANOVA and numeric interaction plots respect the
  selected threshold. Selecting BH with correction disabled in
  regression tables now raises an error.

- Correlation heatmaps now exclude failed adjustments, self-tests and
  repeated matrix-wide hypotheses from BH correction. Inspect
  `Diagnostics` for unavailable tests. Stars respect `Pthresh`. Partial
  Pearson intervals use the Fisher transformation.

- Adjusted Spearman now residualizes ranks and uses approximate
  inference with residual degrees of freedom. Adjusted Kendall tests are
  unavailable. `plotSigCorrelations()` displays each pair once and uses
  the adjusted residuals when covariates are present.

- Point-biserial tests retain insufficient pairs as failed rows.
  Independent-group comparisons retain descriptive differences for
  perfect correlations and suppress the undefined Fisher test.

- [`MultivariableRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MultivariableRegressionTable.md)
  now uses complete cases per outcome. For the prior behavior, request
  `MissingDataStrategy = "drop_sparse_impute"`. Review analytic sample
  sizes and missingness when rerunning analyses.

- Ordinary regression tables suppress invalid estimates after
  separation, non-convergence or rank deficiency. Automatic linear
  models warn on numeric 0/1 outcomes.
  [`PlotBetaProfile()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotBetaProfile.md)
  keeps BH in `FDR` and exposes the requested adjustment in
  `Results$AdjustedPValue`.

- [`MakeCoxRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  uses survey-design covariance for weighted confidence intervals, flags
  sparse weighted events, rejects infinite-coefficient fits and supports
  fully observed event times.

- [`PlotZScore()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotZScore.md)
  and
  [`CreateZScorePlot()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  use Welch tests by default and select tests per outcome. Small groups
  remain visible. Failed tests include reasons in `Results`.
  Significance markers follow the sorted labels and use `Pthresh` for
  both raw and BH values.

- [`MakePairwiseHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/MakePairwiseHeatmap.md)
  and
  [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
  share continuous pairwise tests. Named referents now give comparison
  minus referent in both. Unadjusted tests use Welch or Wilcoxon.
  Adjusted tests use HC3 with approximate Satterthwaite degrees of
  freedom by default. Heatmap colors retain referent scaling. Compare
  `AnalysisDifference` to the table estimate.

- Heatmap stars now use raw p-values by default. Set
  `p_adjust_method = "bonferroni"` to match the table default within
  each outcome. For prior heatmap annotation settings use
  `adjust_scope = "per_group", p_adjust_method = "fdr", star_p = "raw"`.
  Heatmaps include diagnostics and explicit failed contrasts. Numeric
  binary codes require an explicit `continuous_vars` declaration for
  continuous heatmaps.

- [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
  now defaults to Welch ANOVA for three or more independent groups and
  HC3 ANCOVA with approximate Satterthwaite degrees of freedom for
  single contrasts and an approximate Hotelling F for joint tests. For
  prior pooled tests use `anova_method = "classical"` and
  `ancova_method = "classical"`. For the previous robust analysis use
  `ancova_method = "HC3_residual"`.

- Group-level `$Diagnostics` reports exclusions, sparse cells,
  distribution and covariate overlap concerns. Set `diagnostics = FALSE`
  to omit it. For adjusted binary outcomes, `binary_method = "firth"`
  requests penalized likelihood via logistf.

- Failed adjustments stay missing. Exported BH results, model counts,
  binary event display, one-sided direction and pairwise records have
  been corrected. Recheck earlier adjusted analyses and FDR selections.

## SciDataReportR 22.0.0

## SciDataReportR 21.43.0

- GSEA now skips sensitivity adjustment by default. Set
  `sensitivity_size = 15` to reproduce earlier reports. Disabled runs
  retain an empty `Sensitivity` table and omit `SensitivityFDR`.
- GSEA and ORA report configurable tested membership flags. Use
  `size_thresholds = NULL` for the previous column layout.
- [`FreezeTableHeader()`](https://rdastgh1.github.io/SciDataReportR/reference/FreezeTableHeader.md)
  accepts opt-in column filters and display rounding for scrollable HTML
  data frames.

## SciDataReportR 21.42.2

- Run ranked and overrepresentation tests on named sets supplied by any
  assay workflow.
- Interpret WGCNA groups and PCA or PEER loadings. Compare outcomes and
  audit evidence across models.
- Choose missing-data handling separately for each scoring method. Reuse
  training settings on projection.

## SciDataReportR 21.42.0

- Fit and project overlapping feature sets with training-based mean Z
  and oriented PC1 scores or optional GSVA ssGSEA. Inspect membership,
  missingness, coverage and method agreement before interpretation.
- Use `Standardization = "predictor"` to preserve outcome units.
  Continuous volcano objects feed directly into
  [`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md).
- Explore WGCNA parameter sensitivity and within-module networks without
  changing primary assignments.
- Split enrichment plots by collection, cluster redundant sets and audit
  network inclusion.

## SciDataReportR 21.41.13

## SciDataReportR 21.41.12

- [`CreateSummaryTable()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateSummaryTable.md)
  no longer re-evaluates piped calls that use local variables,
  preventing spurious errors when formatting summaries with `gt`.

## SciDataReportR 21.41.11

## SciDataReportR 21.41.10

- `AddToCodebook()` adds multiple variables in one call, with recycled
  metadata and configurable warnings for new values.

## SciDataReportR 21.41.9

- [`CreateSummaryTable()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateSummaryTable.md)
  can return a plain data frame with diagnostic flags and configurable
  highlighting thresholds.

## SciDataReportR 21.41.8

## SciDataReportR 21.41.7

- `PlotSOMMap(glyph = "Radar")` now draws variable-coloured circular
  wedges, with labelled variable legends and independent background-fill
  legends. Wedge outlines default to white; `glyph_colour`,
  `glyph_alpha` and `glyph_linewidth` control outlines and opacity.
  Stored `Circular_static` plots use the new glyphs. Numeric cluster IDs
  retain discrete colours.

## SciDataReportR 21.41.6

## SciDataReportR 21.41.5

- Structure comparisons now store five plots, including network
  comparisons, and SOM grid screen plots are available directly in
  result objects.
- SOM individual and radar cluster colours use the discrete cluster
  palette, including when cluster identifiers are numeric.

## SciDataReportR 21.41.4

## SciDataReportR 21.41.3

- `PlotSOMMap()` adds a plain `fill = "None"` base, static radar glyphs
  and reproducible individual points, with variable-based point colour
  and opacity. Fitted SOM models store `Circular_static` and
  `Cloud_static` ggplots alongside their interactive widgets; rebuilt
  projection widgets also get static versions.

## SciDataReportR 21.41.2

## SciDataReportR 21.41.0

## SciDataReportR 21.40.0

## SciDataReportR 21.39.0

### Unreleased

- [`PlotDirectionalHeatmaps()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotDirectionalHeatmaps.md)
  now maps binary-pair significance columns to the combined heatmap
  annotations. Binary-only heatmaps render correctly, and mixed heatmaps
  retain raw and FDR significance symbols for Phi tiles.

- Shareable exports pool native HDBSCAN cores and, by default,
  hierarchical/Gower medoids. Changed scorers and prepared-mask
  references are recalibrated before training rows are removed.
  Intermediate fold scorers are no longer exported.

- Exported SOM ranges use bounds over pooled group means. A final
  privacy scan detects same-person profile matches and unique single
  values, while allowing common recorded values. Explicit opt-outs warn;
  re-exporting requires the full model. Sensitivity includes actual and
  common-reference NoveltyP shifts.

- The package version remains 21.38.0 pending the next release.

## SciDataReportR 21.38.0

- Projection automatically detects missing columns and handles
  person-level NAs using pattern-specific calibration, training scaling
  and frozen assignments. `vars_cluster` supports renamed columns;
  `min_observed` controls eligibility. `missing_variables` is deprecated
  for one version and no longer controls masking.
- Finalized models retain pooled synthetic summaries (at least five
  people per unit), enabling unforeseen masks on shareable models
  without refitting. Calibration records prepared, training-row or
  synthetic provenance and recovery.
- Shareable SOM exports use `sparse_min = 5`, separate from aggregate
  `min_cell` warnings, and report training and synthetic export
  sensitivity. `ShareSensitivity()` compares support thresholds before
  export.
- Missingness patterns and comparison-specific sample sizes are reported
  in projection diagnostics. Complete-input person-level outputs remain
  unchanged; projection and export restore the caller’s random-number
  state.

## SciDataReportR 21.37.0

### Clustering

- `ProjectCluster(missing_variables = "mask")` projects with absent
  training columns using exact mixture/latent-class marginals,
  restricted prototypes, or least-squares PCA/MCA scores. Training
  scaling is retained. Cross-fitted novelty references and automatic
  Gaussian SOM bandwidths use the same mask.
- `PrepareMaskedProjection()` caches masked calibration on the returned
  model. Training recovery checks report mean ARI and per-cluster
  recall/precision; `Flag_UnreliableCluster` and `PlotMaskRecovery()`
  expose poor recovery.
- `ShareableClusterModel()` exports parameters, aggregate recovery
  checks and quantile references without training tables or plots.
  Prepare masks before export. Medoids and HDBSCAN cores retain
  individual coordinates: these exports are not anonymization. Shareable
  structure comparisons are descriptive. SOM nodes reached by fewer than
  `min_cell` training people, or sitting on one person’s profile, are
  replaced by the mean of the `min_cell` nearest training profiles in
  every exported codebook (`sparse_nodes = "shrink"`, the default);
  `sparse_nodes = "warn"` keeps codes exactly.
- Projected objects retain parameter-only training context; plots
  containing training rows are omitted. Non-SOM structure testing
  remains follow-up work.

## SciDataReportR 21.36.0

## SciDataReportR 21.35.0

## SciDataReportR 21.34.0

### Clustering

- Removed `CheckVariableDirection()` and the direction warning in
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md).
- New `CompareClusterStructure()` tests whether markers **relate** to
  each other the same way in two groups, separately from whether their
  levels differ. It is a Network Comparison Test-style permutation test
  on Spearman partial correlations. It reports the largest edge
  difference (M), the difference in overall strength (S) and every edge
  (Holm-adjusted).
  - An edge counts as meaningful only when it is significant and its
    difference exceeds a no-shift threshold, taken from size-matched
    splits of the reference group.
  - Results are the same whatever the marker scale.
- [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  (finalize) stores a marker-structure reference in
  `ProjectionReference$structure`. `structure_control` sets it.
- `ProjectCluster()` on SOM + Mclust models runs the structure test by
  default (`structure_test`, `structure_n_perm`). It returns
  `ProjectionFit$structure`, overall and within each cluster, and adds a
  “Marker structure” row to `cohort_shift`. A model fitted earlier
  computes the reference on the fly.

## SciDataReportR 21.33.0

## SciDataReportR 21.32.0

## SciDataReportR 21.31.0

### Clustering

- **Soft-3 assignment is the default** for
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md):
  each person’s cluster is weighted over their three closest SOM nodes
  rather than taken from the single closest node. Code written for
  earlier versions will give different clusterings; pass
  `assignment = "hard"` to reproduce them. `Cluster_Hard` and
  `Cluster_Soft` are both always returned.
- Projection onto a frozen map (`ProjectCluster()`) reports, for each
  person, a membership probability and a cross-fitted `NoveltyP` (how
  far they sit from the training map), with Typical / Unusual / Outlier
  fit classes, per-marker drift and cohort-shift summaries.
- New checks: `ScreenSOMGrid()` chooses the map size and
  `CheckSOMResiduals()` shows which markers a person fits poorly.
- The recommendation warns when it rests on unstable clusters or on
  Entropy alone.

### New plots

- `PlotSOMMap3D()`: interactive 3D view of the map, its nodes and people
  (training or projected) in the first three principal components.
- `PlotSoftMembership()`: membership polygon showing where each person
  sits between clusters and where the boundary rule flags them, plus
  threshold-sensitivity curves.
- `PlotMembershipNovelty()`: membership probability against NoveltyP,
  with the Unusual and Outlier cut-offs.
- `PlotClusterFitReview()` and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for grid
  screens: legible model-selection and map-size panels.
- `PlotClusterComposition()` replaces `PlotClusterPrevalence()`.

## SciDataReportR 21.30.0

### Bug fixes

- An undeclared `hms` column no longer stops conditional and isolation
  screening. `outliertree` and `isotree` reject `hms` as an unsupported
  column type and abort on the whole frame, so a single undeclared time
  column silently cost **every finding from both methods** – the run
  completed, every record was left `unavailable`, and only a diagnostic
  recorded why. Such a column is now converted to plain seconds before
  modelling, which is what the existing “compared as plain seconds”
  warning always promised, and the conversion is recorded in an
  `ambiguous_temporal_seconds` diagnostic naming the columns and how to
  declare them. Declaring `Type = clock` still models the column
  circularly; nothing about declared columns changes.
- Temporal columns are converted to seconds by their stored units rather
  than by [`as.numeric()`](https://rdrr.io/r/base/numeric.html), which
  returned minutes for a `difftime` in minutes and could rescale such a
  column silently on the prediction path.

### Review workbook

- The compact review sheet carries a **Codebook category** column, so a
  reviewer can sort or filter the findings by category as they already
  could in the explorer. It appears only when a codebook assigned a
  category to at least one screened column, because an unsupplied
  codebook would otherwise fill the column with `Uncategorized`
  throughout. Supply `codebook` to `DetectDataAnomalies()` – once, at
  detection – or to `CreateAnomalyReviewQueue()` as a late override.

## SciDataReportR 21.29.0

### Bug fixes

- Conditional screening no longer loses findings when the detection
  backend fails to format its own report for one of them. `outliertree`
  can throw while printing a finding (an invalid decimal count, or a
  field width beyond sprintf’s limit), which aborted the whole method
  part-way and silently dropped every finding after the first failure.
  Which findings survived varied from run to run on the same data, so a
  genuine outlier could appear in one report and vanish from the next.
  The finding is now kept and described from the same stored evidence
  the detail panel uses, and a `conditional_explanation_rebuilt`
  diagnostic names the affected columns.
- `ExploreDataAnomalies()` states, in a warning above the tables, when a
  method stopped before finishing and names what stopped it. Technical
  diagnostics are not on the page, so an incomplete run was previously
  invisible.

### Behaviour change: unexpected missingness

- Unexpected missingness now means what it says. A blank is reported
  only when something in the data explains why it is unexpected, which
  is one of two things: a rule learned from another column’s values (the
  previous behaviour, unchanged), or **a group of variables that go
  missing together**, where the record carries most of the group but not
  all of it.
- Those groups are discovered, not declared. Columns are clustered on
  how similarly they go blank, which recovers the forms a wide merged
  frame is built from with no knowledge of what any column measures – so
  a CBC panel is found as a panel. The finding names the group’s
  members, so the report states the pattern it used rather than
  asserting a bare count.
- **The whole-group fallback is removed.** Previously, when nothing
  predicted a blank, the comparison fell back to the entire analysis
  group, so any column at least 95% complete had every one of its blanks
  reported. That is a statement about the column’s completeness, not
  about the record, and on a real wide dataset it accounted for the
  overwhelming majority of findings: on one 116-record file, 466
  reported cells across 196 columns became 71 across 42. A blank
  explained by neither mechanism now records a `missingness_unexplained`
  diagnostic and is not reported.
- The 95%-complete cutoff is no longer a gate on which columns are
  examined. Membership of a group is what matters, so a form only 40% of
  the cohort completed is now screened: among the records that did it, a
  missing item stands out. Columns with blanks that nothing explains are
  listed in a new **Completeness** section of the explorer, with their
  blank count and whether they produced a finding.
- A record missing most of a group has skipped that form and is not
  reported.
- A new **Groups of variables that go missing together** section on the
  explorer page lists each discovered group, its members, how many
  records carry any of it and how many carry all of it, so the grouping
  can be checked before its findings are believed. An over-merged group
  is largely self-limiting: it rarely reaches the completion rate needed
  to report anything.
- New `method_args$missingness` settings: `min_block_events` (5),
  `min_block_size` (3), `block_similarity` (0.8) and `max_block_gap`
  (0.5). Discovered groups are returned in
  `Metadata$Settings$missingness$Blocks`.
- Where both mechanisms apply, a value rule wins only when it actually
  explains the blank. A spurious value split – a sequential date that
  happens to separate the records who skipped a form, for instance – no
  longer displaces the group that genuinely explains it.

### Excel workbook

- The exported workbook now defaults to a **compact** layout built for
  scanning: one visible sheet, one-line rows, and seventeen contiguous
  columns – review order, study ID, source row, measure, variable key,
  recorded value, anomaly type, severity tier, extreme value, why
  flagged, then the seven editable decision fields. Previously every row
  was as tall as its longest cell, with 41 columns across five visible
  sheets, several carrying paragraphs of text.
- A compact workbook is a deliverable, not a round trip: the Evidence,
  Read me, Contributions and Manifest sheets and the long explanation
  columns are not written at all, so `ImportAnomalyReviewDecisions()`
  rejects one with a message saying to export with `layout = "full"`.
  Use `"full"` whenever decisions must be read back into R; it is the
  previous layout, unchanged. On one real file the compact workbook is
  22 KB against 555 KB.
- A compact sheet drops a column only when it cannot apply: Study ID
  with no ID variable, Extreme value when no finding is extreme. The
  editable decision fields are always written, empty, for the reviewer
  to fill in.
- `ExtremeValue`, `ExtremeRatio` and `WeakSupport` now carry readable
  headers (“Extreme value”, “Extreme ratio”, “Weak support”); the
  importer accepts both spellings, so workbooks written before this
  change still import.

### Explorer

- Removed eight standing caveat paragraphs from the page: the source-row
  snapshot note, the reviewer-priority note, the conditional-pattern and
  broad-screening notes, the whole-record and codebook-category notes,
  the issue-count line and the review-order note. The same information
  remains in the collapsible method sections and the Excel workbook.

### Review experience

- Screen everything, review a subset. `CreateAnomalyReviewQueue()` and
  `ExploreDataAnomalies()` take `variables`, and
  `CreateDataAnomalyReport()` takes `review_variables`, limiting which
  findings are listed without changing detection. The models stay fitted
  on the full selection, so a listed finding is still conditioned on
  every screened column, and the coverage summary still describes the
  whole screen. Findings with no attributed field concern a whole record
  and are always listed. In `CreateDataAnomalyReport()` the filter
  applies to the HTML explorer only; the Excel workbook remains the
  complete record of findings.

- Both review tables now carry a dropdown per categorical column:
  extreme value, anomaly type, severity tier, codebook category, method,
  analysis group and analysis. “Variables to review” previously offered
  only anomaly type, so narrowing it to one codebook category meant
  typing into a column search box. A column with fewer than two distinct
  values is left out.

- A value at least ten times further from its column median than any
  other record is marked “Extreme value” and reviewed ahead of every
  severity tier. The kind of finding is the same whether a value is
  slightly or absurdly out of range, so severity alone could sort an
  obvious data-entry error behind dozens of findings that need
  judgement. The test is scale free, needs at least ten other numeric
  values in the column, and is not applied to dates, clock times or
  blanks; the order rationale states the multiple.

- `ExploreDataAnomalies()` draws an interactive anomaly map above the
  tables: one cell per modelled variable and record, grey where no
  anomaly was reported and coloured by kind (blank where comparable
  records have a value, higher than expected, lower than expected,
  unusual given other fields, unusual change over time, other). Hovering
  a cell gives the source row, ID and time value where supplied, the
  recorded value and the reason. Cells carrying several findings take
  the most serious one; findings with no attributed field are counted
  beneath the map rather than placed on it.

- Longitudinal `change`, `trajectory` and `transition` findings are
  typed from their method rather than from the absence of an attributed
  field. They were reported as “Uncommon combination” and ranked at the
  lowest tier alongside exploratory isolation records; they are now
  “Unexpected change over time” or “Uncommon transition” at tier 5. This
  changes the suggested review order of longitudinal results.

- A finding is no longer marked as thinly supported merely for being
  record-level rather than field-level; thin support now means the
  reference comparison itself is small or absent.

- Severity tier is now a visible, sortable column on both tables, and
  the page defines the tiers, the anomaly types in each and why each
  tier outranks the next. It was previously computed but hidden, so the
  suggested review order could not be checked or re-sorted.

- Backend evidence in a selected finding is rendered as named rows
  rather than a raw JSON string, with null and duplicated internal
  fields omitted.

- Suggested review order is now driven by the kind of finding rather
  than by a score percentile compared across methods. Previously every
  scoreless finding sorted last, because `order(..., na.last = TRUE)`
  pushed methods that emit native flags (conditional pattern, cellwise,
  dates) below every scored one, while missingness scores are
  near-constant and collapsed to a percentile of 0.5 that still
  outranked them. An impossible laboratory value could therefore sit
  behind several hundred blanks. Findings now sort by severity of their
  anomaly type – inconsistent with related fields, implausible dates and
  intervals, conditional outliers, distribution outliers, changes and
  transitions, unexpected missingness, rare coded values, then
  exploratory record combinations – with thin reference support demoting
  a finding within its own type instead of ahead of a more serious one.
  `ReviewTier` now holds that severity (1-8) rather than the previous
  four support-based tiers, and `OrderRationale` states the reason.

### Review experience

- Selecting a row under “Variables to review” now types that measure
  into the search box above “Potential data issues” instead of applying
  a hidden filter, so the reason rows disappeared is visible and can be
  edited or cleared in place. “Show all findings” still clears it.
- “Variables to review” shows “Common reasons” in place of “Strongest
  finding”: the kinds of finding recorded for that variable, how many
  records each affects, and one short example of each.
- Recorded values and learned boundaries are rounded for display, so a
  reading stored as 4980.49871276928 reads as 4980.5 in the tables,
  explanations and printed queue. Stored evidence keeps full precision,
  and text, dates and categories are untouched.
- An `hms` column that could be a time of day or an elapsed duration now
  warns instead of stopping the analysis. The column is compared as
  plain seconds without clock-aware wrap-around handling, which is
  correct for a duration and merely loses the circular treatment for a
  clock; declaring `Type` in the codebook or passing `time_types` still
  gives the exact behaviour.

### Bug fixes

- The interactive panel under a conditional finding no longer renders an
  empty chart. Learned conditions are carried as text while the plotted
  columns keep their own types, so a condition on a numeric column
  (`Statin = 0`) was compared as `0 === "0"` and matched nothing: every
  record was filtered out and only the marker line remained. Equality
  and set-membership conditions on numeric columns were affected;
  relational ones worked because JavaScript coerces those. Both sides
  are now cast to the column’s own type.

- That panel also draws the learned boundary the finding is stated
  against, so “above the subgroup boundary of 285” is visible rather
  than implied, reports how many records meet the conditions instead of
  a generic caveat about counts, and says plainly when no record meets
  them.

- Interval findings state the comparison in words instead of a signed
  day count and a pair of bounds.
  “`A -> B: -849 days; screening bounds 0 to 0`” now reads “B falls 849
  days before A; in comparable records the two dates fall on the same
  day”, which is what bounds of 0 to 0 were trying to say.

- A missingness finding whose comparison group is wholly complete now
  reads “Blank, although every other record in this analysis group has a
  value (114 of 114)” rather than “114 of the 114 other records”.

- `DetectDataAnomalies()` conditional pattern screening no longer flags
  most of the sample on frames containing zero-inflated counts or
  rarely-endorsed items. A numeric column with fewer than `min_distinct`
  distinct values (new setting, default 10) is now compared as a
  category, because its near-zero spread made every departure from the
  dominant value read as an extreme conditional outlier. On a 115-record
  frame of continuous measures plus usually-zero counts the flag rate
  falls from 64% to under 1%, with a planted impossible value still
  detected. Date and clock columns are never converted. A
  `conditional_discrete_as_categorical` diagnostic names the converted
  columns; `min_distinct = 0` restores the previous behaviour.

- The printed and PDF view of “Variables to review” now shows the
  Anomaly type column, which previously appeared only in the interactive
  tables, and omits columns that are constant in the report. \##
  Performance

- `DetectDataAnomalies()` unexpected-missingness screening is far faster
  on wide frames. The predictor design is now built once per analysis
  group instead of once per variable, which removed a cost quadratic in
  the number of variables, and a new `max_predictors` setting
  (default 200) screens candidate predictors by marginal association
  before each tree is fitted. On a 1072-variable frame the step drops
  from roughly five minutes to about thirteen seconds. The step also
  reports progress on frames with more than 50 variables to screen.
  Raising `max_predictors` widens the search at a proportional cost; a
  `missingness_predictors_screened` diagnostic records when the screen
  engaged.

- **Behaviour change.** `missingness` screening now judges a blank
  against the rest of the record instead of against overall column
  completeness. For each field it fits one small `rpart` tree per
  analysis group, predicting whether the field is blank from the other
  selected fields’ values and their own missing/observed indicators, and
  flags a blank only when its leaf holds at least `min_reference`
  records of which at least `min_observed_fraction` carry a value. A
  field collected from only part of the sample is therefore no longer
  reported for the records that legitimately skip it, while a blank
  among the records that should have a value still is. This replaces the
  previous search over one-field comparison groups, which kept whichever
  group scored highest and so fired on groups that were complete by
  chance. `method_args$missingness` gains `cp` and `maxdepth` and drops
  `numeric_bins`; `rpart` is a new import, shipped with every R
  installation.

- Missingness explanations now name the comparison group: “Blank,
  although 142 of 142 records with Sex = Female have a value”, replacing
  “Missing; 142 of 142 comparable records have a value”. The detection
  cells and the queue’s short reason share one helper, so the two cannot
  diverge.

- One canonical anomaly taxonomy, `ScidrAnomalyTypes()`, replaces the
  overlapping `ReviewCategory` and `FindingType` vocabularies. Every
  finding carries exactly one of ten types, shown as a sortable
  **Anomaly type** column with a matching filter on both the variables
  table and the findings table. Stored category values change; reviewer
  decisions and queue fingerprints do not.

- The explorer drops its developer-facing views: “Technical results”
  (per-record scores, per-cell evidence, date and interval evidence,
  participant summary) and “Queue diagnostics”. All of it remains on the
  result and queue objects and in the Excel workbook; the coverage
  summary stays on the page.

- “Record combinations to review” is merged into “Potential data
  issues”. Whole-record findings are now distinguished by their anomaly
  type rather than by a separate table.

- `ExploreDataAnomalies()` no longer emits DT’s “data is too big for
  client-side DataTables” warning, whose advice (server-side processing)
  a standalone file cannot use.

## SciDataReportR 21.28.0

- Added automatic `missingness` screening with supported,
  leave-one-participant-out comparisons. Flags are review candidates,
  not predictions of error; skip logic and study design may explain
  blanks. Set `methods` explicitly to disable it.

- The explorer starts with **Variables to review**, ranked by strongest
  supported evidence, with distinct source-record counts and lightweight
  miniature distributions. Selecting a variable filters findings.

- Condensed **Why flagged** text in HTML and Excel, retaining full
  comparison evidence in details. Added compatibility for previous
  workbook wording without changing snapshot fingerprints or reviewer
  decisions.

- New `CreateDataAnomalyReport()` runs anomaly detection, builds the
  review queue and writes the two files a collaborator needs in one
  call: a standalone interactive HTML explorer that opens in any browser
  without R, Quarto or a network connection, and the Excel review
  workbook. It adds no detection behaviour of its own, forwarding to
  `DetectDataAnomalies()`, `DetectLongitudinalAnomalies()` (through its
  `longitudinal` argument), `CreateAnomalyReviewQueue()`,
  `SaveDataAnomalyExplorer()` and `ExportAnomalyReviewQueue()`. Missing
  optional packages are reported once before any modelling runs rather
  than after it.

- New `SaveDataAnomalyExplorer()` writes `ExploreDataAnomalies()` to a
  single self-contained HTML file, locating pandoc inside a Quarto or
  RStudio installation when it is not on the PATH. Without pandoc, a
  sidecar dependency directory is kept and reported instead of failing.

- New `SummarizeAnomalyDecisions()` reports what reviewers concluded
  after `ImportAnomalyReviewDecisions()`, grouped by status, variable,
  analysis, priority or reviewer, with proposed corrections and review
  progress. It is read-only: no corrections are ever applied to source
  data.

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods for
  `DataAnomalyResult` and `AnomalyReviewQueue` replace printing a bare
  list, reporting coverage, flags per method and stratum, cutoff
  provenance and the next step.

- **Behaviour change:** score-only methods now flag the top 1 percent of
  scores within each method and stratum by default, through the new
  `flag_percentile` argument on both detectors, so a screen produces
  review candidates instead of an unclassified column of scores.
  Explicit `thresholds` and native conditional, date and cellwise flags
  always take precedence, and `flag_percentile = NULL` restores the
  previous unflagged behaviour. A percentile cutoff is a review budget,
  not an estimated error rate.
  `CreateAnomalyReviewQueue(include_ranked = TRUE)` now also tops a
  percentile-defaulted method up to `top_n` highest-scoring candidates,
  so adding a default cutoff never shrinks a review queue. Methods with
  a native or user cutoff are unchanged.

- The explorer opens with a short “How to read this page” section for
  readers who have never used the package, and the coverage summary
  distinguishes a default percentile cutoff from a native or explicit
  one.

- `digest` moves from Suggests to Imports; it is required by every
  review queue rather than optional.

## SciDataReportR 21.27.0

- RevalueData and cross-sectional anomaly detection support explicit
  clock/duration declarations through codebook Type, TimeUnit and
  TimeFormat or named overrides. Intake retains typed physical
  values/classes/units and records TimeMetadata; numeric/text conversion
  is explicit and atomic. Detection uses duration seconds and circular
  clock pairs, preserving originals and mapping findings/explanations
  back to source columns. Clock sensitivity replacements and SHAP keep
  pairs together; interactive 24-hour views and unit-aware evidence are
  available. Ambiguous hms requires classification, invalid clocks are
  never wrapped, and old results/workbooks are not refit. Other codebook
  types remain presentation-only in detection; explicit temporal
  declarations now control modeling transformations.

- Anomaly detectors, review queues and explorers accept optional
  `codebook` presentation metadata without recoding data or changing
  scores, issue IDs or fingerprints. Codebook category filters are
  distinct from issue types; isolation inspection categories come from
  the five strongest positive saved column effects. Main and printed
  queues omit review decisions, retained in finding details and Excel.
  The explorer explains all methods with readable names and renames Cell
  evidence to Variable-level evidence. Matching older workbooks remain
  supported.

- Isolation column explanations now default to fast batched replacement
  screening (`explanation_args$method = "sensitivity"`), preserving
  native scores and review decisions. `FeatureSensitivity` reports
  signed score decreases and replacement ranges, with interactive
  column-screening charts and Excel method labels. These effects are not
  additive, error probabilities, or proposed corrections. Explicit
  `method = "shap"` retains slower adjusted SHAP, its contribution
  waterfalls and simulation diagnostics. Screening no longer requires
  fastshap. Explanations use separate fingerprints and retain legacy
  workbook support.

- Review queues now include top scored-only candidates by default (opt
  out with `include_ranked = FALSE`). The simplified explorer shows an
  overview, one queue, and selected evidence, with technical tables
  collapsed. Suggested review order uses transparent evidence tiers and
  within-method/stratum score percentiles, not error probabilities.
  Interactive record comparisons offer selectable variables without
  claiming model attribution. Excel shares derived ordering, preserves
  old imports and maps decisions by issue ID after sorting.

- Anomaly detection now defaults to all supported columns without
  requiring RevalueData(); supplied IDs/strata are excluded from
  automatic model selection. Explorer plots default on when available
  and select the first issue. Print output uses complete static review
  tables; score-only methods are explicitly unclassified. Rare coded
  values and matching-date patterns get clearer wording.

- Anomaly review now uses scrollable, deferred-rendered DT tables with
  selected-row evidence panels under **Potential data issues**. Labels
  and variable names are visible together. Shared HTML/Excel
  explanations describe direction, learned conditions, reference counts
  and boundaries without changing snapshot evidence.
  `IncludePlots = TRUE` enables locally bundled, on-selection
  interactive distributions, date intervals and retained participant
  histories.

- Added optional-ID collaborator queues via
  `CreateAnomalyReviewQueue()`, `ExportAnomalyReviewQueue()` and
  `ImportAnomalyReviewDecisions()`. Snapshot fingerprints bind decisions
  to unchanged findings; Excel review supports subsets and
  blank-preserving updates. `ExploreDataAnomalies()` now starts with the
  shared worklist and retains the original technical views.

- Fixed literal HTML appearing in expanded anomaly rows. Explorer tables
  now use a scoped theme, readable review status, prioritized visible
  columns, technical fields separated from review decisions.

- `ExploreDataAnomalies()` renders row details only on selection and
  stores retained source values once instead of repeating them in each
  method grid. History plotting is now opt-in with
  `IncludePlots = TRUE`.

- `DetectDataAnomalies()` now includes `dates` in its default methods,
  screening date ranges and learned within-row date intervals.
  Date/timestamp inputs also work in other detectors via recorded local
  day conversions. New `date_pairs` controls pair selection;
  `DateResults` retains readable evidence and study IDs. Selected
  `id_var` columns are excluded from features.

- Added `covariates` to
  [`PlotPhiHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPhiHeatmap.md)
  and
  [`PlotDirectionalHeatmaps()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotDirectionalHeatmaps.md).
  Adjusted binary associations use partial Pearson correlations with
  pairwise complete cases and rank-based degrees of freedom. All
  directional blocks support adjustment; failed adjustments are reported
  without significance. Existing calls without covariates retain their
  estimates and tests.

- Added `PlotDataAnomalyTrajectories()` for ggplot histories for
  selected participants. Nonfinite DDC residuals are now unavailable
  cells with diagnostics rather than anomaly evidence.

- Added `DetectDataAnomalies()`, `DetectLongitudinalAnomalies()`, and
  `ExploreDataAnomalies()` for codebook-label-aware review of unusual
  records, individual values, change rates, trajectories, and
  categorical transitions. Results retain row alignment, method-specific
  scores, and explicit diagnostics; source data remain unchanged.

## SciDataReportR 21.26.0

## SciDataReportR 21.25.0

## SciDataReportR 21.24.0

- [`BuildFeatureWGCNA()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  accepts `n_modules` for an exact non-grey module count using
  average-linkage eigengene clustering after dynamic tree cutting. Final
  colors follow module size, and the object records requested and final
  counts. The default retains height-based merging and existing colors.

- Interaction plots now share a navy-teal-orange gradient across
  continuous moderator points, fitted lines, and confidence bands, with
  explicitly marked saturation beyond mean +/- 1 SD. A separate colored
  line legend identifies each fitted moderator value; categorical fitted
  lines are also more prominent.

## SciDataReportR 21.23.2

- Restored rectangular
  [`PlotDirectionalHeatmaps()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotDirectionalHeatmaps.md)
  with `predictor_vars` (columns) and `outcome_vars` (rows), legacy
  positional character vectors, and deprecated `xVars`/`yVars`. Square
  mode remains the default; rectangular FDR correction uses only
  requested pairs.

## SciDataReportR 21.23.1

- Fixed covariate adjustment in
  [`PlotPointCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPointCorrelationsHeatmap.md)
  after binary mapping, using pair-specific complete cases and the
  shared correlation engine.

- Pearson partial-correlation tests in both correlation heatmaps now use
  residual degrees of freedom based on design rank, including singular
  designs.

- `AnalyzeFeatureDifferentialAbundance()` fits limma moderated linear
  models across a wide feature matrix (group contrasts or a numeric
  predictor, covariates, and paired or repeated samples through
  `block_var`), and `PlotFeatureDifferentialAbundance()` draws the
  per-contrast volcano plot. This is the shared engine behind the
  differential abundance functions in ProteomicsAnalyzeR and
  MetabolomicsAnalyzeR.

## SciDataReportR 21.23.0

## SciDataReportR 21.22.0

## SciDataReportR 21.21.0

- [`CreateClusterModel_SOM_KMeans()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_KMeans.md)
  clusters equally weighted SOM nodes using a frozen, regularized
  Mahalanobis metric. Full-pipeline stability refits the node covariance
  transform. Projection preserves SOM node-inherited labels and reports
  map fit, centroid distances, signed margins, and disagreement.
  Silhouettes identify nodes versus participants; shared PCA review axes
  now read Training PC1/PC2 with explained variance.

- [`CreateClusterModel_Hierarchical()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_Hierarchical.md)
  and
  [`CreateClusterModel_SOM_Hierarchical()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_Hierarchical.md)
  add dendrogram-based numeric and SOM-node workflows with the shared
  model review, profile plots, subsample stability, and
  `ProjectCluster()` structure. Direct projection uses frozen medoids
  and reports training agreement, distances, margins, distance
  percentiles, and range checks. SOM projection retains frozen-map
  diagnostics without inventing membership probabilities.

- Clustering worker detection calls
  [`parallelly::availableCores()`](https://parallelly.futureverse.org/reference/availableCores.html)
  directly, avoiding the deprecated `future` re-export that can fail
  during CI checks.

## SciDataReportR 21.20.0

- Inferential matrix plots and heatmaps identify raw versus FDR-adjusted
  significance in their subtitles. Pairwise matrices identify the
  selected star adjustment method. Adjusted subtitles also state the
  correction scope (matrix, outcome, predictor, or pairwise family).

- `plotSigInteractions()` selects interaction pairs from matrix Results
  and Metadata and reuses
  [`PlotInteractionEffectsContinuous()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotInteractionEffectsContinuous.md)
  for model-based partial-residual displays, pooled SD axes, confidence
  ribbons, and slope annotations. Optional patchwork layouts are
  returned as attributes.

- [`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)
  supports categorical stratification, optional group-adjusted pooled
  models, pooled-SD scaling, and optional within-group BH families.
  [`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md)
  dodges group estimates, accepts named lists, wraps facet labels,
  shares requested x ranges, and can annotate interaction p-values
  without a separate interaction plot function.

- [`PlotInteractionEffectsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotInteractionEffectsMatrix.md)
  adds pooled-sample standardized slope matrices, simple-slope tests and
  intervals, sample counts, and optional moderator-specific covariate
  effects. Multilevel moderators use a joint interaction F-test. Matrix
  fills now show standardized slope differences only for significant
  interactions, retaining reversal hatching and stars; existing result
  branches and aliases remain available.

- Statistical inference functions now expose a tidy `Results` tibble and
  model provenance through `Metadata`, preserving existing return
  elements. Raw p-values control default significance; select
  `PVar = "PValueFDR"` for FDR-based decisions. Failed requested
  relationships remain visible and warn.

- [`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md)
  tests mixed pairs in both orientations, includes logical categories,
  retains missing effect sizes, and reports failed/missing pairs.
  Kruskal-Wallis tables now include H-based eta-squared. All three FDR
  scopes are documented; existing defaults and covariate exclusion are
  preserved.

## SciDataReportR 21.19.0

## SciDataReportR 21.18.0

- Optional Gaussian soft assignment stores its resolved training
  bandwidth for projection. The inverse kernel is unchanged. Grid-screen
  refits can use `cores` (or pipeline `stability_cores`); failures are
  recorded with success rates. Screen plot labels use portable ASCII
  text for PDF rendering.

- `stability_type = "seed"` varies SOM and mixture seeds on all
  participants with the grid held fixed. Supplying both stability types
  averages their two mean ARIs for AHP reproducibility. Tables identify
  `StabilityType` and report per-cluster mean Jaccard and refit success
  rates.

### Breaking changes

- LOO projection now calibrates one shared quantile for the overall OR
  cluster far rule. Models store the shared quantile, attained training
  rate and cutoffs; novelty baselines, overall excess and
  chance_flag_rate use that attained rate. Explicit training-distance
  projection retains the uncalibrated behaviour.

- The minimum candidate group size is now three. Every group label
  includes its size; Holm adjustment and neighbourhood definitions are
  unchanged.

- New clustering/projection tests use embedded data only. The binary
  regression fixture is removed; expected values are written directly in
  the regression test.

- SOM projection uses per-person soft certainty for soft models and node
  certainty for hard models. New per-person FitClass labels describe
  distance and membership; FitClass_Legacy retains the deprecated
  node-based classes. NoveltyGroups separates group-level neighbourhood
  concentration tests from per-person far-from-map flags. Neighbourhoods
  use training LOO far rates, smoothed toward 1-q below ten training
  people, with Holm adjustment and a minimum group size. A separate
  overall binomial test reports far-from-map excess against 1-q. No
  inference uses the one-person-node baseline. NodeN, Flag_OnePersonNode
  and descriptive unfamiliar-profile/chance baselines are added.
  ProjectCluster now names its data argument `data`; `new_df` remains
  accepted with a lifecycle warning.

- SOM projection defaults to leave-one-out distance cutoffs. Set
  `distance_reference = "training"` for the previous cutoffs. Training
  outputs retain SOM_Distance and add SOM_Distance_LOO without refits.

- SOM stability summaries and fit plots report mean ARI only; ARI
  quantile columns are removed; the legacy joint grid screen also uses
  mean ARI only. Default clusters, AHP weights and automatic map-only
  grid selection are unchanged. Legacy argument names also remain as
  metadata aliases.

### Changes

- SOM mixture arguments now use `seed_mixture`, `seed_stability`,
  `mixture_*`, `candidate_min_nodes_per_cluster`,
  `far_distance_quantile` and `clear_membership_threshold`. Old names
  warn and remain accepted; shared pipelines and projection use the same
  names. Model names EEI/VVI/EEE/VVV are accepted alongside IDs.
  `explore` and the two retired grid-sizing arguments now give
  deprecation warnings.

- `ProbFit` adds boundary reason counts/shares and a boundary threshold
  grid. The default 0.20 margin / 0.60 entropy thresholds are review
  conventions.

- `som_epochs` exposes the existing 100-epoch default throughout fitting
  and refits. `ModelInfo_SOM$diagnostics` adds map quality, node U
  values and a seeded border-alignment permutation diagnostic.

- Training individual outputs now carry `NodeN` and
  `Flag_OnePersonNode`. A message explains node certainty when more than
  5% of complete participants are on one-person nodes.

- SOM mixture candidate tables and plots now include `BoundaryPct` (a
  share). Optional `Boundary` AHP weights favour fewer boundary
  participants; default weights are unchanged. `ahp_sensitivity`
  compares weight schemes without refits.

- New `ScreenSOMGrid()` chooses the SOM grid size from the map alone,
  before any mixture is fitted, so no value of k and no Mclust
  covariance model affects the map. It trains every candidate side with
  several seeds, and with seeds plus jitter (every participant kept),
  and reports variance captured, quantization and topographic error,
  trustworthiness and continuity, empty, one-person and low-density
  nodes, and neighbour stability.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  screening figure and `SOMGridDecisionTable()` gives a formatted table.

- New `SelectSOMGrid()` applies the selection rule to a screen without
  refitting: a floor of 10 nodes per clustering variable; a ceiling from
  the smoothed share of one-person (10%) and empty (5%) nodes, from
  measurement noise (the first map whose quantization error is below
  `sqrt(sum(jitter_sd^2))`), and a cap of 30 nodes per variable (or
  `max_nodes`); and the 5 \* sqrt(n) target moved into that range. It
  warns when the floor is above the ceiling, when the chosen map looks
  folded, or when its trustworthiness is below 0.80.

- [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  now runs this screen when no grid size or `map_from` is supplied,
  trains the chosen map, prints the choice, and returns the screen in
  `ModelInfo_SOM$grid_screen` for review. Settings can be passed with
  the new `grid_screen_args`. Exploratory and finalized fits on the same
  data and seed now get the same automatic grid.

- The previous k- and parameter-based automatic sizing (20 nodes per
  planned profile, 3 nodes per mixture parameter, capped at 10
  participants per node) is retired. `min_nodes_per_parameter` and
  `min_participants_per_node` now only label the fit table; candidates
  with fewer nodes than parameters are still marked ineligible.
  `SOMMapSupport()` and the `"map"` scope of `ScreenSOMGridStability()`
  are superseded by `ScreenSOMGrid()`.

- `min_nodes_per_cluster` now defaults to 10 and gives a single warning
  listing every candidate k with fewer nodes per cluster on the chosen
  map. Explicit grids below 10 nodes per clustering variable give a
  warning.

## SciDataReportR 21.17.0

- [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
  now reports Cohen’s f on pooled average ranks for unadjusted
  nonparametric comparisons with more than two groups, using
  [`effectsize::rank_epsilon_squared()`](https://easystats.github.io/effectsize/reference/rank_epsilon_squared.html)
  followed by
  [`effectsize::eta2_to_f()`](https://easystats.github.io/effectsize/reference/eta2_to_f2.html).
  This replaces the mislabeled rank eta-squared estimate. Perfect
  separation returns `Inf`; undefined estimates return `NA`. Other
  effect-size estimators are unchanged, and documentation distinguishes
  their measurement scales.

- Added DOI-backed citations for R, GitHub, and the package website,
  with separate guidance for all-version and version-specific archive
  DOIs.

- Added Zenodo metadata for future releases with the package
  description, author ORCID, contributor credit, and MIT license.

## SciDataReportR 21.16.0

- SOM + Mclust now reports actual participant/node disagreement in
  `Flag_NodeDisagreement` during training and projection, and resolves
  tied soft probabilities deterministically. Documentation clarifies why
  hard and soft assignment share model-fit indices and can yield the
  same participant classes.

- Categorical plotting and analysis inputs now share safeguards: finite
  whole-number numeric codes with at most 10 observed values convert
  locally with a warning. Other numeric categorical inputs fail early
  and explain how to explicitly prepare a factor. No new arguments are
  required. Declared categories above 10 observed groups warn and
  continue. Continuous analysis inputs are unchanged.

- [`PlotContinuousDistributions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotContinuousDistributions.md)
  now supports numeric binary `Fill` columns, excludes grouping columns
  from automatic outcome selection, rejects explicit grouping/outcome
  overlap, and uses the group variable label for its legend.

- `DiagnosticLikelihoodRatioTable()` applies the same policy to numeric
  categorical predictors (including codes with 3–10 levels) and strata;
  binary outcome checks remain unchanged.

## SciDataReportR 21.15.0

- [`PlotSplitCorrelationHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSplitCorrelationHeatmap.md)
  displays correlations within two strata of long data as paired
  triangles, with separate FDR correction, labelled axes, missing-result
  diagnostics, and optional Plotly widgets. The design is based on the
  original wrapper written by Aparna Bhattacharyya.

- `MakeComparisonTable(addQ = TRUE)` adds Benjamini-Hochberg FDR
  q-values across valid main outcome tests, with one test per outcome
  and separate q-value highlighting. Pairwise corrections remain within
  outcome. The option also passes through
  [`MakeFacetCatComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeFacetCatComparisonTable.md)
  for correction within each constituent table.

## SciDataReportR 21.14.0

- Plot and formatted-table functions that show p-value stars now support
  `IncludeTrendSymbol = TRUE`, which adds `†` for nominal trends
  (`0.05 < p <= 0.10`) without changing significance thresholds or
  defaults.

- Stability refits and common-method benchmarks now resolve automatic
  workers from a conservative memory estimate (the smaller of 50%
  physical RAM and 75% currently available RAM), retain a worker/memory
  audit in settings, and run pairwise-memory methods serially by
  default. Benchmark screens no longer retain every full-data candidate
  model unless `keep_models = TRUE`; selected confirmation models remain
  projectable. The default HDBSCAN benchmark set is reduced to three
  representative settings.

- SOM + Mclust automatic maps now supplement the k-informed
  20-nodes-per- planned-profile target with a mixture-support floor. New
  `min_nodes_per_parameter = 3` uses Mclust’s free-parameter count after
  SOM preprocessing to size automatic maps, while explicit dimensions
  are never changed. Fit and map-screen tables report mixture nodes,
  parameters, nodes-per-parameter, and overparameterized candidates,
  which remain visible but are ineligible for a composite
  recommendation.

- Automatic SOM + Mclust sizing now also applies the map-health ceiling
  `min_participants_per_node = 10`. New `SOMMapSupport()` reports the
  competing parameter-support and occupancy constraints before fitting.
  Candidate tables and fit-review points identify supported,
  under-supported, and over-parameterized mixtures. Finalized fits can
  use `map_from` to reuse an exploratory map’s design while
  recalculating preprocessing on their finalization data.

- SOM + Mclust stability now supports an opt-in participant-deletion
  curve via `stability_fractions` (default `0.90`). It retains
  all-participant ARI/P05 as the primary final-partition result while
  adding VI, NMI, and Fowlkes–Mallows companions; exact memory-safe
  co-membership cohesion and cross-mixing summaries; split/merge
  diagnostics; and frozen-scale matched phenotype-profile
  correlation/RMSE recovery. New stability-panel plots and documentation
  make these explanatory diagnostics available without excluding
  boundary participants or substituting them for ARI.

- [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  now uses one deterministic, seeded full-cohort batch SOM fit.
  Experimental consensus-SOM and median-only fitting controls have been
  removed. New-model provenance records the initial codebook, batch
  mode, epochs, grid, topology, neighbourhood, preprocessing, and
  node-level mixture; existing consensus-era objects remain projectable
  through their frozen fitted components.

- SOM + Mclust automatic map resolution is now k-informed rather than
  driven solely by training-cohort size. Exploratory fits use
  `max(k_range)` and finalized fits use `final_k`, targeting
  approximately 20 nodes per maximum planned phenotype unless dimensions
  are supplied explicitly. The map screen now evaluates
  10/20/30-nodes-per-maximum-profile candidates plus 3x3 and 10x10
  anchors, reporting expected nodes per requested profile. Grid design,
  boundary prevalence, and all-/non-boundary stability diagnostics are
  retained in review output so map selection remains a reviewer
  decision.

- SOM + Mclust adds `assignment = "hard"` or `"soft"` (soft-3 default).
  All models retain hard BMU-node labels, proximity-weighted soft class
  probabilities, entropy, margin, and boundary diagnostics in training
  and projection output. Stability retains all-participant ARI as
  primary and now reports reference-defined non-boundary ARI/Jaccard as
  secondary sensitivity diagnostics without excluding or relabeling any
  participant.

- [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  gains `lpa_bootstrap_n`, defaulting to `0`. tidyLPA’s mclust backend
  previously ran a bootstrap likelihood-ratio test and `MclustBootstrap`
  (100 resamples each) for every candidate fit, which dominated fitting
  time (about 10 times slower per fit). BLRT columns are `NA` and left
  out of the fit plot unless `lpa_bootstrap_n` is set; stability refits
  never run the bootstraps.
  [`CreateClusterModel_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_MClust.md)
  (and the PCA + Mclust pipeline) never reported these results, so it
  now always skips them; its candidate fits are correspondingly faster.

- New `PlotClusterPrevalence()` draws a cluster-by-feature heatmap of
  the percentage of participants with each binary feature (for example,
  a marker beyond a clinical cutoff, a diagnosis, or a medication), with
  the whole cohort alongside for reference.

- New `PlotClusterSplits()` follows participants from k to k + 1
  clusters for each model family of an exploratory
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  model (or any table of assignments) as an alluvial plot, with a
  transition table reporting whether each added cluster splits an
  existing one (`ParentPurity`, `SplitCluster`, `SplitRetained`) or
  reshuffles participants (lower `ParentPurity`).

- [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  fit tables now summarize participants’ posterior probabilities for
  every candidate (`PosteriorMean`, `PosteriorMedian`,
  `PropLowPosterior` below `low_prob_threshold`), and `"Posterior"` can
  be weighted in the composite rank index. Subsample stability adds core
  metrics computed among participants confidently assigned in the
  reference fit (`StabilityCoreProportion`, `StabilityARI_Core`,
  `StabilityJaccard_CoreMean`, `StabilityJaccard_CoreMin`); these legacy
  descriptive outputs do not replace all-participant ARI as the primary
  final-partition reproducibility result.

- [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  uses node-based phenotype definitions. Participant assignment is
  either the best-matching node’s Mclust class (`"hard"`) or a
  proximity-weighted combination of nearby node posteriors (`"soft"`);
  it never recalibrates a separate participant-level mixture.

- [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  gains `stability_candidates = "best_per_k"`, which runs subsample
  stability on the best candidate at each number of profiles so
  reproducibility can inform the choice of k. Stability refits now fit
  only the shortlisted candidates.

- [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  stability is much faster: each resample now trains one SOM and fits
  every candidate on its codebook, instead of retraining the SOM for
  every candidate. The new `stability_top_n` limits stability to the top
  candidates by the composite index (eligible first), so a large
  candidate grid can be screened with resampling. Assessed candidates
  are recorded in `Stability$settings$candidates_assessed`, and every
  candidate’s node assignment is returned in
  `ModelInfo_MClust$node_assignments`.

- [`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
  no longer fails with “missing value where TRUE/FALSE needed” when the
  codebook omits the optional `Recode`, `Code`, `Type`, or `Label`
  columns; absent optional columns are treated as blank, as documented.

## SciDataReportR 21.13.0

## SciDataReportR 21.12.0

- [`MakeCoxRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  now screens event-predictor pairs with ordinary or survey-weighted Cox
  proportional hazards models and returns labelled `gt` tables, tidy
  hazard ratios, FDR correction, concordance, and proportional hazards
  diagnostics compatible with
  [`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md).

- SOM + Mclust `SOM_Distance` is now the Euclidean distance to the
  best-matching unit, in Z-score units. It was previously kohonen’s
  squared distance. Distance flags are unchanged because they use
  quantiles; distance means, SDs, and z-scores change scale. Models
  fitted with earlier versions still project on their original squared
  scale.

- SOM + Mclust training and projection now decompose each participant’s
  SOM distance into per-variable residuals (`SOMFit$residuals`,
  `ProjectionFit$residuals`), record the largest contributor
  (`Top_Distance_Variable`, `Top_Distance_Share`), and summarize
  variable contributions. `ProjectionFit$variable_drift` and its plot
  compare each variable’s misfit in the projected cohort with training,
  showing which measures drive projection drift.

- `ProjectionFit$summary` for SOM + Mclust adds `excess_high_distance`
  (share beyond the training high-distance cutoff minus the share
  expected without drift) and `cluster_occupancy_js_divergence`
  (phenotype prevalence drift).

- [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  gains `lpa_min_node_n` to leave sparse or empty SOM nodes out of the
  mixture fit (they are classified afterwards by the fitted model),
  `min_cluster_prop` to recommend only candidates whose smallest profile
  holds a minimum share of participants, and `criteria_weights` to
  weight the composite rank index directly or through an Analytic
  Hierarchy Process pairwise-comparison matrix with its consistency
  ratio. The fit table adds `MinProfileParticipantN`,
  `MinProfileParticipantProportion`, and `Eligible`, and the
  recommendation is now described as a composite rank index.

- [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  exploratory runs no longer stop with “This tidyProfile has no data
  attached” after fitting every candidate. A model/`k` combination that
  mclust cannot estimate (tidyLPA returns fit indices without class
  assignments) is now recorded as failed in
  `ModelInfo_MClust$diagnostics$lpa_fit_diagnostics` and left out of the
  candidate table.

- `CreateClusterModel_SOM_MClust(method = "finalize")` with
  `stability_resamples > 0` now records the user-specified `final_k` and
  `final_model` in `Specification$selected`, reports a “User-specified”
  recommendation, and leaves the AHP columns `NA` instead of scoring the
  single candidate.

- SOM + Mclust training fits now label poorly represented participants
  `"Poor fit to training structure"`, matching `ProjectCluster()`, so
  training and projected `Projection_Fit_Class` values can be compared
  directly.

- `ProbFit$individual` from SOM + Mclust training and projection no
  longer carries the matched node’s codebook vector under the `Z_`
  variable names; those values remain in `ProbFit$node`.

## SciDataReportR 21.11.0

## SciDataReportR 21.10.0

## SciDataReportR 21.9.0

## SciDataReportR 21.8.0

## SciDataReportR 21.6.0

## SciDataReportR 21.5.0

## SciDataReportR 21.4.0

## SciDataReportR 21.3.0

## SciDataReportR 21.2.0

- Clustering stability now retains 90% of participants per full-pipeline
  subsample refit by default, so it measures whether assignments persist
  after removing a random 10% of participants. The retained fraction is
  recorded as `Stability$settings$resample_fraction = 0.90`.

- Mclust candidate plots now use consistent descriptive model legends,
  such as `Model 6: varying variance, varying covariance`, derived from
  one shared model registry. The clustering documentation now explains
  each supported variance and covariance structure.

## SciDataReportR 21.1.0

## SciDataReportR 21.0.2

- [`PlotVolcanoEffects()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotVolcanoEffects.md)
  can now color both raw-p and FDR volcano plots by an analyte category
  supplied as a `Variable`/`Category` data frame or named vector.
  Unmapped analytes remain visible in grey.

- `PlotVolcanoEffects(LabelMode = "raw")` now explicitly labels analytes
  that pass the raw p-value threshold. The existing `"significant"`
  value remains a compatible alias, while `"fdr"` continues to use
  adjusted p-values.

## SciDataReportR 21.0.1

- Mclust, PCA + Mclust, MCA + Mclust, and SOM + Mclust now share
  tidyLPA’s mclust backend and explore all supported covariance models
  by default: models 1 (EEI), 2 (VVI), 3 (EEE), and 6 (VVV). Models 4
  and 5 remain unavailable because they require OpenMx.

- [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
  now displays adjusted Type II ANCOVA p-values when the grouping
  variable has a non-syntactic name requiring backticks in model
  formulas. Previously the model fit and effect size succeeded, but the
  p-value row lookup missed the backtick-quoted term and rendered a
  blank cell.

- [`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)
  no longer emits tidyselect deprecation warnings while building its
  report tables, and biomarker-performance source code now passes the
  package portability check for non-ASCII characters.

## SciDataReportR 21.0.0

## SciDataReportR 20.24.0

### Clustering API is standardized around fitted pipelines and one projector

- **Stability now measures participant-overlap refit reproducibility.**
  Each replicate refits the complete clustering pipeline on an 80%
  participant subsample and compares those participants’ refitted
  assignments with their full-data reference assignments by `.row_id`.
  Projection is no longer part of stability. ARI is the primary
  partition metric, model seeds vary by replicate, and SOM grid
  dimensions remain fixed to the reference fit.

- **Breaking unreleased clustering-output cleanup.** Finalized fits and
  projections now return `DataWithClusters` (formerly
  `df_with_clusters`) and `ClusterVariableName` (formerly
  `ClusterName`). The mistyped `ModelInfo_Mclust`, public
  `complete_rows`, `CandidateAudit`, and injected `.scidr_rowid` columns
  have been removed and replaced by a consistently labeled `.row_id` in
  mergeable row-level outputs. `ModelInfo_MClust` is the canonical
  Mclust-specific layer; `ModelInfo` remains the generic compatibility
  alias.

- SOM + Mclust now reports `MinProfileNodeN`/`MaxProfileNodeN` alongside
  their explicit proportions, and `BLRTStatistic`/`BLRTPValue`. The
  candidate plot includes an unselected BLRT p-value panel with a
  neutral 0.05 reference line.

- Clustering constructors now use
  `CreateClusterModel_<reduction>_<method>()`, for example
  [`CreateClusterModel_PCA_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_PCA_MClust.md)
  and
  [`CreateClusterModel_SOM_HDBSCAN()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_HDBSCAN.md).
  Fitted objects use matching `Pipeline_<reduction>_<method>` classes.

- `ProjectCluster(object, new_df)` is the single public projection
  interface. It dispatches from the fitted pipeline class and retains
  each method’s frozen preprocessing, reduction, support checks, and
  projection diagnostics.

- [`CreateSOMClusterModel()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md),
  [`ProjectSOMCluster()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md),
  [`Pipeline_SOMClust()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md),
  and
  [`Project_SOMClust()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  remain for established SOM compatibility. The first two emit lifecycle
  deprecation warnings and delegate to the canonical API.

### The SciData palette is now the default categorical color scheme

- Every plot the package produces now draws categorical color from
  [`SciDataPalette()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataPalette.md).
  Previously each function chose its own: some fell back to ggplot2’s
  default hue palette, others hardcoded a tableau-style vector, an
  [`hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html) name, or a
  `paletteer` string. Clusters, groups, cohorts, and category levels now
  look like one system across the whole package.

- **Only categorical color changed.** Continuous and diverging scales
  (correlation and effect-size heatmaps, the p-value scales) are
  untouched, as are the meaning-carrying scales: PASS/WARNING/FAIL
  status, the signed significance ladders, RCI classification, volcano
  significance tiers, the grey used for missing data, and the grey
  reserved for the density-based `Noise` cluster.

- **Fixes a latent failure.**
  [`CreatePCATable()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  and
  [`CreateZScorePlot()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  shared a 20-color vector that went straight into
  [`scale_color_manual()`](https://ggplot2.tidyverse.org/reference/scale_manual.html),
  so both failed with `Insufficient values in manual scale` once a plot
  had more than 20 variable categories. Package plots now extend the
  palette instead of erroring, however many categories a variable has.

- Labels drawn inside filled shapes now pick black or white by
  background luminance.
  [`PlotCategoricalDistributions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCategoricalDistributions.md)
  draws its labels inside the bars, and the palette’s darker colors
  would have made them unreadable.

- Palette arguments keep their existing signatures.
  `PlotClusterBoxplot(Palette)`, `PlotSplitViolin(color_palette)`,
  `PlotSpiderChart(Palette)` and `Plot2GroupStats(palette)` all still
  accept exactly what they accepted before; only the default changed.
  [`PlotSpiderChart()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSpiderChart.md)
  and
  [`Plot2GroupStats()`](https://rdastgh1.github.io/SciDataReportR/reference/Plot2GroupStats.md)
  now default to `NULL`, meaning “use the package palette” - passing
  `"Dark 3"` or `"pals::alphabet"` explicitly works as it always did.

- [`SciDataPalette()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataPalette.md)
  itself is unchanged, including erroring when asked for more than its
  34 colors.

### Cluster occupancy figures removed from the clustering pipelines

- The `occupancy` bar chart is no longer attached to `ModelInfo$plots`
  by
  [`CreateClusterModel_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_MClust.md),
  [`CreateClusterModel_KMeans()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_KMeans.md),
  [`CreateClusterModel_PCA_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_PCA_MClust.md),
  [`CreateClusterModel_PCA_KMeans()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_PCA_KMeans.md),
  [`CreateClusterModel_HDBSCAN()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_HDBSCAN.md),
  [`CreateClusterModel_Gower_PAM()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_Gower_PAM.md),
  [`CreateClusterModel_LatentClass()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_LatentClass.md),
  [`CreateClusterModel_MCA_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_MCA_MClust.md),
  or
  [`CreateSOMClusterModel()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md).
  Cluster sizes are already reported in the fit tables and in
  `ProbFit$individual`, so the figure added a panel without adding
  information.

- `PlotClusterOccupancy()` is unchanged and still exported, so the plot
  can still be drawn directly from a model’s `DataWithClusters`.

- The training-versus-projected occupancy comparison in the `Project*`
  functions is unaffected: it compares two distributions rather than
  describing one, which is a projection-quality check rather than a
  restatement of the cluster sizes.

### Symmetric p-value matrices are corrected once per pair

- [`ApplyFDRCorrection()`](https://rdastgh1.github.io/SciDataReportR/reference/ApplyFDRCorrection.md)
  treated a symmetric matrix - the shape produced whenever a variable
  set is correlated against itself, as
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md)
  does when `outcome_vars` is left `NULL` - as a family of `n * (n - 1)`
  tests, when only `n * (n - 1) / 2` were run. New `symmetric` argument,
  defaulting to `"auto"`, detects the case and corrects each pair once,
  mirroring the adjusted values back so the matrix stays symmetric. Pass
  `symmetric = FALSE` for the old behavior or `symmetric = TRUE` to
  require it.

- Repeating every p-value equally leaves the BH adjustment unchanged.
  Bonferroni, Holm and Hochberg results can change. The change depends
  on the method and the values being adjusted.

- Self-comparisons on the diagonal are excluded by default. Use
  `include_diagonal = TRUE` to include them.

### Misspelled variables are now an error instead of a silent result change

- The matrix and heatmap functions used to handle an unknown variable
  name five different ways.
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md),
  [`PlotAnovaRelationshipsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnovaRelationshipsMatrix.md),
  [`PlotChiSqCovar()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotChiSqCovar.md),
  [`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md),
  `PlotNumInteractionEffectsMatrix()` and
  `PlotCatInteractionEffectsMatrix()` dropped the name silently,
  returning a smaller results matrix with no warning that anything had
  gone missing;
  [`PlotPhiHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPhiHeatmap.md)
  and
  [`PlotPointCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPointCorrelationsHeatmap.md)
  failed with base R’s `"undefined columns selected"`, which never named
  the offending variable; and
  [`PlotDirectionalHeatmaps()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotDirectionalHeatmaps.md)
  and
  [`PlotSpiderChart()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSpiderChart.md)
  each raised their own differently worded error. All of them now stop
  with one message that names both the variable and the argument it was
  supplied to, for example
  `Variables not found in`data`: NOPE (supplied to`predictor_vars`)`.

- **A misspelled covariate was the more serious case.**
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md),
  [`PlotChiSqCovar()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotChiSqCovar.md),
  [`PlotAnovaRelationshipsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnovaRelationshipsMatrix.md),
  [`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md)
  and `PlotNumInteractionEffectsMatrix()` silently ignored a covariate
  that did not match a column, so the function computed and reported
  **unadjusted** statistics while the caller believed they were
  adjusted. Unknown covariates now error.

- Validation happens against the data frame as supplied, before ordinal
  handling renames anything, so variables legitimately removed by
  `TreatOrdinalAs` are unaffected. Auto-detected variable sets
  (`variables = NULL`) still work as before, and
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md)
  still reports covariates dropped by ordinal handling through
  `CovariatesMissing`.

- New internal helpers `ScidrValidateVariables()` and
  `ScidrValidateVariable()` provide the single message format, replacing
  the `unique(intersect(as.character(vars), names(Data)))` idiom that
  caused the silent dropping.

### Significance stars agree across the package

- Six separate star implementations disagreed on whether the cut points
  were inclusive: a p-value of exactly 0.001 earned `***` in
  [`MultivariableRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MultivariableRegressionTable.md)
  and
  [`PlotInteractionEffectsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotInteractionEffectsMatrix.md)
  but only `**` in
  [`PlotSplitViolin()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSplitViolin.md),
  while every plot caption stated the strict `<` form regardless. All of
  them now route through one `ScidrPValueStars()` using inclusive upper
  bounds (`p <= 0.05` is `*`), which matches
  [`rstatix::add_significance()`](https://rpkgs.datanovia.com/rstatix/reference/add_significance.html)
  — already used by
  [`PlotPhiHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPhiHeatmap.md),
  [`PlotPointCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPointCorrelationsHeatmap.md)
  and
  [`PlotAnovaRelationshipsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnovaRelationshipsMatrix.md)
  — and is verified against it at every boundary.

- Captions and legend labels now state `<=` to match the thresholds
  actually applied. This affects
  [`geom_starcaption()`](https://rdastgh1.github.io/SciDataReportR/reference/geom_starcaption.md),
  [`MakePairwiseHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/MakePairwiseHeatmap.md)
  captions,
  [`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md)
  legend labels, and the
  [`Plot2GroupStats()`](https://rdastgh1.github.io/SciDataReportR/reference/Plot2GroupStats.md)
  shape legend (whose `cut(right = TRUE)` breaks were always inclusive
  despite reading `<`).

### Other fixes

- [`PlotDirectionalHeatmaps()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotDirectionalHeatmaps.md)
  had the deprecated `yVars` in formal position 3, so
  `PlotDirectionalHeatmaps(df, vars, TRUE)` bound `TRUE` to `yVars`
  rather than `Relabel`. All deprecated formals are now trailing, as
  elsewhere in the package.

- [`PlotDirectionalHeatmaps()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotDirectionalHeatmaps.md)’s
  `Ordinal` argument was documented as “reserved for future use” and as
  not affecting the computed tiles, but it is passed to
  [`PlotPointCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPointCorrelationsHeatmap.md)
  and does change how ordinal variables are treated in the
  binary~continuous block. The documentation now describes what it
  actually does.

## SciDataReportR 20.23.0

- Clustering pipelines no longer return a flat `plots` list. Figures are
  stored beside the object they describe, following the layout
  [`CreateSOMClusterModel()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  already used: `fit_plot` reviews candidates, `ModelInfo$plots`
  describes the selected solution, `ModelInfo$FitDiagnostics$plots`
  describes how individual training cases sit inside it, `ProbFit$plots`
  describes membership confidence, `Stability$plots` describes bootstrap
  reproducibility, and `ProjectionFit$plots` describes projected cases
  against the frozen training reference. The previous `plots` list mixed
  aliases, duplicated entries under two names, and stored interactive
  widgets alongside `ggplot` objects; it has been removed.

- Every method now carries figures appropriate to that method rather
  than a shared lowest common denominator. K-means and Gower/PAM gain
  per-participant silhouette profiles, elbow and average-silhouette
  curves; Mclust gains BIC, ICL, entropy, and classification-uncertainty
  maps; HDBSCAN gains density-grid review and per-cluster persistence;
  latent class analysis gains item response profiles; and the PCA/MCA
  pipelines lead with scree and loadings. All methods gain a frozen
  two-dimensional review map, cluster centre profiles, and a distance
  histogram/boxplot/ECDF triad against a frozen high-distance cutoff.

- `Project*Cluster()` results gain `ProjectionFit`, which triages every
  projected case against the frozen training reference into `Good fit`,
  `Uncertain membership`, `Poor fit to training structure`, or
  `Potential novel phenotype`, and adds `Projection_Fit_Class` to
  `DataWithClusters`. This extends the triage
  [`ProjectSOMCluster()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  already performed to all clustering methods.

- [`CreateSOMClusterModel()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  and
  [`ProjectSOMCluster()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  keep their existing figures unchanged. The SOM model gains
  `ModelInfo_SOM$plots$occupancy` and `Stability$plots`; the projection
  exposes its diagnostics as `ProjectionFit` (still also available as
  `SOMProj`) and gains `som_grid_map`.

- `CreateSOMClusterModel(method = "finalize", stability_resamples > 0)`
  now refits through the exploratory path by a direct recursive call
  rather than evaluating a reconstructed call in the caller’s frame,
  which failed when arguments were supplied as local variables.

- Bootstrap stability resamples now preserve observed factor levels, and
  the MCA pipeline freezes its reduction on observed categories only.
  Previously every MCA stability replicate could fail when a resample
  dropped a rare category, and a declared-but-unobserved factor level
  made projection fail outright. `ProjectCluster()` now warns and treats
  categories absent from the training model as incomplete cases instead
  of erroring.

- New exported figure helpers: `PlotClusterOccupancy()`,
  `PlotClusterMap()`, `PlotClusterSilhouette()`,
  `PlotClusterCentreHeatmap()`, `PlotClusterCentreProfile()`,
  `PlotClusterComposition()`, and `PlotClusterDiagnostic()`.
  `PlotProjectionDiagnostics()` has been renamed to
  `PlotClusterDiagnostic()`.

## SciDataReportR 20.22.0

## SciDataReportR 20.21.0

## SciDataReportR 20.20.0

## SciDataReportR 20.19.0

## SciDataReportR 20.18.0

## SciDataReportR 20.17.0

## SciDataReportR 20.16.0

## SciDataReportR 20.15.0

- [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
  now reports absolute Cohen’s d for two-group parametric comparisons,
  including covariate-adjusted d from estimated marginal means, and
  Cohen’s f for multi-group omnibus comparisons. Effect-size captions
  identify the scales present, provide qualified magnitude guides, and
  warn when d and f should not be compared numerically.

## SciDataReportR 20.14.0

## SciDataReportR 20.13.0

## SciDataReportR 20.12.0

- [`PlotVolcanoEffects()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotVolcanoEffects.md)
  now reports more detail in its `ResultsTable` and point tooltips.
  Continuous outcomes gain `R` (zero-order Pearson correlation) and
  `AdjustedR` (covariate-adjusted partial correlation). Two-group
  categorical outcomes gain `Group1Level`, `Group2Level`, `Group1Mean`,
  and `Group2Mean` (raw predictor means within each group). These values
  also appear in the `Tooltip` column so they show up when the plot is
  passed to `plotly::ggplotly(tooltip = "text")`.
- New
  [`FreezeTableHeader()`](https://rdastgh1.github.io/SciDataReportR/reference/FreezeTableHeader.md)
  wraps a `gtsummary` table (or data frame) so its header row stays
  frozen while scrolling long tables in HTML Quarto/R Markdown output.
- [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
  now uses safe internal names for its pairwise columns. Previously
  contrast labels such as `"3 - 1"` produced column names like
  `pw_X3...1`, whose trailing `...1` collided with tidyverse name-repair
  and broke downstream tibble round-trips (for example
  [`gtsummary::as_kable_extra()`](https://www.danieldsjoberg.com/gtsummary/reference/as_kable_extra.html),
  and therefore
  [`FreezeTableHeader()`](https://rdastgh1.github.io/SciDataReportR/reference/FreezeTableHeader.md)).
  Displayed contrast headers are unchanged.
- [`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)
  now extracts regression results directly from model coefficient tables
  and formats the final display with `gt`, avoiding the slow per-model
  [`gtsummary::tbl_regression()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_regression.html)
  path. Fitted model objects are now skipped by default; set
  `ReturnModels = TRUE` to include them in `ModelSummaries`.
- [`ReadSciData()`](https://rdastgh1.github.io/SciDataReportR/reference/ReadSciData.md)
  now uses
  [`data.table::fread()`](https://rdrr.io/pkg/data.table/man/fread.html)
  for ordinary delimited files when available, which substantially
  speeds up large `.csv`, `.tsv`, and `.txt` imports. Set
  `fast_delimited = FALSE` to force the previous `readr` path.

## SciDataReportR 20.11.0

## SciDataReportR 20.10.0

## SciDataReportR 20.9.0

## SciDataReportR 20.8.0

## SciDataReportR 20.7.0

## SciDataReportR 20.6.0

## SciDataReportR 20.5.0

- [`UnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  was renamed to
  [`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)
  and
  [`plotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
  was renamed to
  [`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md)
  to match the package’s naming conventions. The old names remain
  available as backwards-compatible synonyms (soft-deprecated).
- [`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)
  now returns a `Results` element: a tidy dataframe of estimates,
  confidence intervals, and p-values, one row per term.
- [`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md)
  now plots from the `Results` dataframe, and also accepts a (filtered)
  `Results` dataframe directly. Objects created by older package
  versions still plot via a fallback extraction.

## SciDataReportR 20.4.0

## SciDataReportR 20.3.0

## SciDataReportR 20.2.0

## SciDataReportR 20.1.0

## SciDataReportR 20.0.0

## SciDataReportR 19.14.0

## SciDataReportR 19.13.0

## SciDataReportR 19.12.0

## SciDataReportR 19.11.0

## SciDataReportR 19.10.0

## SciDataReportR 19.9.0

## SciDataReportR 19.8.0

## SciDataReportR 19.7.0

## SciDataReportR 19.6.0

## SciDataReportR 19.5.0

## SciDataReportR 19.4.0

## SciDataReportR 19.3.0

## SciDataReportR 19.2.0

## SciDataReportR 19.1.0

## SciDataReportR 19.0.0

## SciDataReportR 18.0.0

## SciDataReportR 17.3.0

## SciDataReportR 17.2.0

## SciDataReportR 17.1.0

## SciDataReportR 17.0.0

### Dependency stability

- Internalized the minimal half-violin geom used by
  [`PlotSplitViolin()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSplitViolin.md)
  so the split-violin workflow no longer depends on the archived
  `gghalves` package.

## SciDataReportR 16.25.0

### Documentation and infrastructure positioning

- Repositioned the package as scientific workflow infrastructure for
  reproducible life science data reporting.
- Expanded the README with workflow families, a visualization gallery,
  implemented methods, function dependency chains, and future
  heatmap/volcano plot roadmap items.
- Reorganized pkgdown navigation and reference topics around workflows,
  visualization functions, projection chains, and reusable
  infrastructure.
- Clarified the downstream relationship between
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md),
  [`add_r_and_stars()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnnotations.md),
  and
  [`geom_starcaption()`](https://rdastgh1.github.io/SciDataReportR/reference/geom_starcaption.md).
- Added a Quarto getting-started article based on the R/Medicine
  workflow narrative.

### Workflow-oriented public names

- Added canonical workflow-oriented names for reusable objects, models,
  projections, plots, and metadata workflows.
- Added `CreatePCAObject()`, `CreateMCAObject()`,
  [`PlotZScore()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotZScore.md),
  `PlotPathway_KT()`, `MakeDataDictionary()`, `ProjectZScore()`,
  [`ProjectSOMCluster()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md),
  `CreateZScoreObject()`, `CreateMScoreObject()`,
  `CreateNormativeTScoreModel()`, and
  [`CreateSOMClusterModel()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md).
- Preserved backward compatibility: the older public names remain
  exported as wrappers and do not emit lifecycle warnings.
- Documented `PlotPathway_KT()` as a SciDataReportR visualization that
  is expected to move to a future metabolomics-focused package.

## SciDataReportR 16.24.0

## SciDataReportR 16.23.0

## SciDataReportR 16.22.0

## SciDataReportR 16.21.0

## SciDataReportR 16.20.0

## SciDataReportR 16.19.0

## SciDataReportR 16.18.0

## SciDataReportR 16.17.0

## SciDataReportR 16.16.0

## SciDataReportR 16.15.0

## SciDataReportR 16.14.0

## SciDataReportR 16.13.0

## SciDataReportR 16.12.0

## SciDataReportR 16.11.0

## SciDataReportR 16.10.0

## SciDataReportR 16.9.0

## SciDataReportR 16.8.0

## SciDataReportR 16.7.0

## SciDataReportR 16.6.0

## SciDataReportR 16.5.0

## SciDataReportR 16.4.0

## SciDataReportR 16.3.0

## SciDataReportR 16.2.0

## SciDataReportR 16.1.0

## SciDataReportR 16.0.0

## SciDataReportR 15.12.0

## SciDataReportR 15.11.0

## SciDataReportR 15.10.0

## SciDataReportR 15.9.0

## SciDataReportR 15.8.0

## SciDataReportR 15.7.0

## SciDataReportR 15.6.0

## SciDataReportR 15.5.0

## SciDataReportR 15.4.0

## SciDataReportR 15.3.0

## SciDataReportR 15.2.0

## SciDataReportR 15.1.0

## SciDataReportR 15.0.0

## SciDataReportR 14.19.0

## SciDataReportR 14.18.0

## SciDataReportR 14.17.0

## SciDataReportR 14.16.0

## SciDataReportR 14.15.0

## SciDataReportR 14.14.0

## SciDataReportR 14.13.0

## SciDataReportR 14.12.0

## SciDataReportR 14.11.0

## SciDataReportR 14.10.0

## SciDataReportR 14.9.0

## SciDataReportR 14.8.0

## SciDataReportR 14.7.0

## SciDataReportR 14.6.0

## SciDataReportR 14.5.0

## SciDataReportR 14.4.0

## SciDataReportR 14.3.0

## SciDataReportR 14.2.0

## SciDataReportR 14.1.0

## SciDataReportR 14.0.0

## SciDataReportR 13.6.0

## SciDataReportR 13.5.0

## SciDataReportR 13.4.0

## SciDataReportR 13.3.0

## SciDataReportR 13.2.0

## SciDataReportR 13.1.0

## SciDataReportR 13.0.0

## SciDataReportR 12.22.0

## SciDataReportR 12.21.0

## SciDataReportR 12.20.0

## SciDataReportR 12.19.0

## SciDataReportR 12.18.0

## SciDataReportR 12.17.0

## SciDataReportR 12.16.0

## SciDataReportR 12.15.0

## SciDataReportR 12.14.0

## SciDataReportR 12.13.0

## SciDataReportR 12.12.0

## SciDataReportR 12.11.0

## SciDataReportR 12.10.0

## SciDataReportR 12.9.0

## SciDataReportR 12.8.0

## SciDataReportR 12.7.0

## SciDataReportR 12.6.0

## SciDataReportR 12.5.0

## SciDataReportR 12.4.0

## SciDataReportR 12.3.0

## SciDataReportR 12.2.0

## SciDataReportR 12.1.0

## SciDataReportR 12.0.0

## SciDataReportR 11.5.0

## SciDataReportR 11.4.0

## SciDataReportR 11.3.0

## SciDataReportR 11.2.0

## SciDataReportR 11.1.0

## SciDataReportR 11.0.0

## SciDataReportR 10.34.0

## SciDataReportR 10.33.0

## SciDataReportR 10.32.0

## SciDataReportR 10.31.0

## SciDataReportR 10.30.0

## SciDataReportR 10.29.0

## SciDataReportR 10.28.0

## SciDataReportR 10.27.0

## SciDataReportR 10.26.0

## SciDataReportR 10.25.0

## SciDataReportR 10.24.0

## SciDataReportR 10.23.0

## SciDataReportR 10.22.0

## SciDataReportR 10.21.0

## SciDataReportR 10.20.0

## SciDataReportR 10.19.0

## SciDataReportR 10.18.0

## SciDataReportR 10.17.0

## SciDataReportR 10.16.0

## SciDataReportR 10.15.0

## SciDataReportR 10.14.0

## SciDataReportR 10.13.0

## SciDataReportR 10.12.0

## SciDataReportR 10.11.0

## SciDataReportR 10.10.0

## SciDataReportR 10.9.0

## SciDataReportR 10.8.0

## SciDataReportR 10.7.0

## SciDataReportR 10.6.0

## SciDataReportR 10.5.0

## SciDataReportR 10.4.0

## SciDataReportR 10.3.0

## SciDataReportR 10.2.0

## SciDataReportR 10.1.0

## SciDataReportR 10.0.0

## SciDataReportR 9.17.0

## SciDataReportR 9.16.0

## SciDataReportR 9.15.0

## SciDataReportR 9.14.0

## SciDataReportR 9.13.0

## SciDataReportR 9.12.0

## SciDataReportR 9.11.0

## SciDataReportR 9.10.0

## SciDataReportR 9.9.0

## SciDataReportR 9.8.0

## SciDataReportR 9.7.0

## SciDataReportR 9.6.0

## SciDataReportR 9.5.0

## SciDataReportR 9.4.0

## SciDataReportR 9.3.0

## SciDataReportR 9.2.0

## SciDataReportR 9.1.0

## SciDataReportR 9.0.0

## SciDataReportR 8.23.0

## SciDataReportR 8.22.0

## SciDataReportR 8.21.0

## SciDataReportR 8.20.0

## SciDataReportR 8.19.0

## SciDataReportR 8.18.0

## SciDataReportR 8.17.0

## SciDataReportR 8.16.0

## SciDataReportR 8.15.0

## SciDataReportR 8.14.0

## SciDataReportR 8.13.0

## SciDataReportR 8.12.0

## SciDataReportR 8.11.0

## SciDataReportR 8.10.0

## SciDataReportR 8.9.0

## SciDataReportR 8.8.0

## SciDataReportR 8.7.0

## SciDataReportR 8.6.0

- Initial CRAN submission.
