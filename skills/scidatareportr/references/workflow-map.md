# SciDataReportR workflow map

Use this map to choose a workflow from the analytical goal. Read `api-reference.md` for exact arguments, return structures, and specialized options.

## Intake, metadata, and codebooks

| Goal | Prefer | Prerequisite and downstream flow |
| --- | --- | --- |
| Inspect/import a CSV, Excel, SPSS, or common scientific export | `InspectFile()` then `ReadSciData()` | Inspect problematic files before importing; then build metadata with `Codebook_CreateTemplate()` if no codebook exists. |
| Apply a codebook to values and labels | `RevalueData()` | Use immediately after data and codebook loading, before EDA. Continue with `$RevaluedData`. |
| Create, display, or update a data dictionary | `Codebook_CreateTemplate()`, `Codebook_MakeDictionary()`, `Codebook_FormattedDictionary()`, `Codebook_AddVariable()`, `Codebook_Update()` | Keep the codebook authoritative as derived variables are added. |
| Harmonize study codebooks | `Codebook_Merge()`, `Codebook_MergeApp()` | Resolve conflicts before combining/revaluing datasets. |
| Recode missing values or classify variables | `RevalueData()`, `ReplaceMissingLabels()`, `ConvertOrdinalToNumeric()`, `GetNumVars()`, `GetCatVars()`, `GetBinaryVars()` | Check the missing codes and the other recoding instructions in the codebook before calling `RevalueData()`. |

## Merge and cohort quality control

| Goal | Prefer | Prerequisite and downstream flow |
| --- | --- | --- |
| Audit a planned or completed merge | `Merge_Validate()`, `Merge_SafeMerge()`, `Merge_PlotValidation()`, `Merge_ExploreValidation()` | Check keys, duplicates, unmatched IDs, rows, and variables before using the merged frame. |
| Compare dataset versions or cohorts | `Dataset_Compare()`, `Dataset_ExploreComparison()` | Specify the keys. Review the tables and `$Plots` before pooling. |
| Merge fragmented or time-adjacent records | `Merge_FragmentedRecords()`, `Merge_ByClosestTime()` | Document the matching rule and validate results afterward. |

## EDA and descriptive reporting

For continuous longitudinal measurements aligned to referent time zero, use
`InterpolateLongitudinalData()` with `variables = vars_toInterpolate`. It returns
participant/target estimates, variable-specific support diagnostics, summaries,
metadata, and built-in QC plots. Check `Diagnostics` before merging: visit
proximity alone does not establish measurement support. No extrapolation is
performed. `monoH.FC` is the default, with an independent segment-extrema audit
that also detects overshoot near turning points in nonmonotone data.

| Goal | Prefer | Prerequisite and downstream flow |
| --- | --- | --- |
| Assess missingness | `PlotMissingData()` | Run after codebook-based recoding. |
| Profile distributions | `PlotContinuousDistributions()`, `PlotCategoricalDistributions()`, `PlotTimeDistribution()`, `IQROutliers()` | Select variables using the type helpers where useful. |
| Produce summaries or Table 1 | `CreateSummaryTable()`, `MakeTable1()`, `CreateStatisticsTable()` | Leave labels attached so human-facing output uses them. |
| Assemble a figure panel | `AssemblePlots()` | Supply completed ggplot objects; do not save plots unless requested. |

## Comparisons, associations, and regression

| Goal | Prefer | Prerequisite and downstream flow |
| --- | --- | --- |
| Compare variables across a group | `MakeComparisonTable()` | Use `group_var`, `variables`, and optional `covariates`; request effect sizes/pairwise contrasts only when needed. |
| Visualize two-group or distribution differences | `Plot2GroupStats()`, `PlotSplitViolin()`, `PlotZScore()`, `PlotPValueComparisons()` | Pass a fitted `MakeComparisonTable()` to `PlotPValueComparisons()` or, for two groups, `Plot2GroupStats()` to retain the original tests and adjustment. |
| Compare several groups with one reference | `MakePairwiseHeatmap()` | Supply the scientific referent; its scaling defines all displayed contrasts. Choose the FDR family across groups, variables, or the displayed matrix intentionally. |
| Screen continuous-variable associations | `PlotCorrelationsHeatmap()`, `PlotAssociations()`, `PlotMiningMatrix()` | Define the FDR family intentionally. For symmetric matrices, `triangle = "upper"` or `"lower"` displays each pair once without changing returned results. |
| Screen binary or mixed-variable associations | `PlotPhiHeatmap()`, `PlotPointCorrelationsHeatmap()`, `PlotDirectionalHeatmaps()` | Use Phi for binary-binary and point-biserial for binary-continuous pairs; use the directional heatmap only when one mixed-variable overview is needed. Preserve the binary mapping so the positive level remains interpretable. |
| Compare correlations across two independent groups | `PlotCorrelationComparisons()` | Define reference and comparison groups explicitly when needed; DeltaR is comparison minus reference. Inspect per-cell test availability/status and approximation metadata before interpreting p-values. |
| Run univariable screening | `MakeUnivariateRegressionTable()` | Use `ApplyFDRCorrection()` on the appropriate result family, then optionally `PlotForestFromTable()`. |
| Estimate survival or compare hazards | `Survival_Analyze()`, `Survival_Plot()` | Check event coding and time units. Use `method = "kaplan_meier"` for unadjusted curves, optionally by `group_var`. Use `method = "cox"` for hazard ratios with optional covariates. |
| Plot standardized regression coefficients | `PlotBetaProfile()` | Fit a separate model per predictor for one continuous outcome. Use `PlotZScore()` for group means. |
| Screen many effects against one outcome | `PlotVolcanoEffects()` | Choose outcome type and effect metric deliberately; inspect FDR results rather than treating labels or color as the analysis. |
| Fit mutually adjusted or penalized models | `MultivariableRegressionTable()` | Use only when the modeling question calls for joint adjustment; inspect model diagnostics/results. |
| Explore interaction effects | `PlotInteractionEffectsContinuous()`, `PlotInteractionEffectsMatrix()` | Specify outcome, predictor, and covariates with current argument names. |
| Evaluate diagnostic evidence from categorical test results | `DiagnosticLR_CreateTable()` then `DiagnosticLR_PlotHeatmap()` or `DiagnosticLR_PlotForest()` | This is diagnostic accuracy, not a nested-model test. Define outcome-positive and binary-predictor positive levels before calculation; retain zero/infinite likelihood ratios unless a justified continuity correction is requested. |
| Assess agreement of two measurement methods | `PlotBlandAltman()` | Use agreement limits and mean-difference structure; do not substitute a correlation for method agreement. |

## Biomarkers, projection, and clustering

| Goal | Prefer | Prerequisite and downstream flow |
| --- | --- | --- |
| Evaluate one or many biomarkers | `Biomarker_EvaluatePerformance()`, `Biomarker_ScreenPerformance()` | Choose binary versus continuous outcome handling and validation deliberately. |
| Create and project standardized scores | `ZScore_CreateObject()` then `ZScore_Project()` | Reuse the fitted object for future cohorts rather than recalculating parameters. |
| Apply a robust reference scale | `MScore_CreateObject()` then `MScore_Project()` | Reuse the reference medians and median absolute deviations. |
| Create and project PCA | `PCA_CreateObject()` then `PCA_Project()`; use `PCA_Plot()` and `PCA_ExtractComponentSummary()` to interpret | Fit in the training cohort and project new data with the same object. `CreatePCATable()` is a compatibility alias. |
| Reduce nominal categorical measures | `MCA_CreateObject()` then `MCA_Project()` | Use MCA for interpretable categorical dimensions without clustering; review scree, loadings, and category contributions before interpreting dimensions. |
| Build/project normative T scores or reliable change | `NormativeTScore_CreateModel()` then `NormativeTScore_Apply()`; `RCI_CreateObject()` then `RCI_Project()` | Keep the trained object and document the reference cohort. |
| Cluster a cohort | `CreateClusterModel_*()` selected by data type; `Cluster_Project()` for future cohorts | Choose continuous, mixed, categorical, density, PCA, SOM, or latent-class workflows based on the data and scientific question. For many nominal variables requiring both reduction and clustering, use `CreateClusterModel_MCA_MClust()` rather than standalone MCA. Review stability and fit before finalizing. |
| Use the legacy SOM/LPA workflow | `CreateClusterModel_SOM_MClust()` | Prefer the current constructor over deprecated `Pipeline_SOMClust()`. |

## Imaging, pathway, longitudinal, and specialized figures

| Goal | Prefer | Prerequisite and downstream flow |
| --- | --- | --- |
| Derive FreeSurfer bilateral measures or ICV ratios | `DeriveFreesurferVolumes()` from BHP Utilities | Verify source ASEG/DKT names and the ICV variable; keep the returned `Freesurfer_derivation_log` attribute with derived measures. |
| Summarize/reveal transitions | `SummarizeTransitions()`, `PlotSwimmerTransitions()`, `PlotTimeSwimmer()` | Confirm participant IDs, ordering, and visit/time variables first. |
| Specialized plot selection | Search `api-reference.md` for spider, swimmer, and cluster figures | Use the dedicated vignette/Rd documentation before selecting a specialized plot. |

## Object flow rules

- `Create*Object()` / `CreateClusterModel_*()` fits an object; use its matching `Project*()` or `Apply*()` function for new data.
- `RevalueData()` produces the labelled analysis frame consumed by EDA, tables, and plots.
- Result objects from correlation, regression, diagnostic-LR, pathway, and clustering workflows feed their documented annotation, visualization, and projection helpers.
- The full generated catalog is the fallback for any export not named above.

## Shared feature analyses

- Fit overlapping panels with `FeatureSet_CreateScoreObject()`. Inspect exclusions, participant coverage and orientation. Use `FeatureSet_ProjectScores()` for validation. Supply the measured rank background explicitly for ssGSEA and keep normalization off for independent projection.
- Request `Standardization = "predictor"` for original outcome units per predictor SD. Match `standardization_sample = "model_complete"` across regression tables and continuous volcano plots. Pass the volcano object directly to `PlotForestFromTable()`.
- Use `WGCNA_CreateObject()` with `AssessResolution` for parameter sensitivity or `AnalyzeSubmodules` for parent-specific networks. Use `fit$CombinedData` for regression with the non-grey eigengenes in `fit$ScoreNames`. For a separate table with IDs, supply `sample_id` and use `fit$EigengeneData`. Check split status before using `fit$Submodules$EigengeneData`.
- Use `Pathway_PlotEnrichment(collection_var = ...)` for separate plots. `Pathway_CalculateOverlap(cluster_cutoff = ...)` supplies nodes and edges to `Pathway_PlotOverlapNetwork(return_data = TRUE)`.
- Before comparing estimates, check for duplicate and unmatched keys. Match on the variable and effect scale. An odds ratio of one is the null value.
