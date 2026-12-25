# Updating older SciDataReportR scripts

## Which function does the analysis need?

When you run an older script, a deprecation warning gives the name to
use in its place. For example,
[`PlotZScore()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotZScore.md)
compares group means on a standardized scale. Calls to
[`CreateZScorePlot()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
and
[`ZScore_Plot()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
still work and point to
[`PlotZScore()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotZScore.md).
Keep using
[`PlotBetaProfile()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotBetaProfile.md)
for standardized regression coefficients.

``` r

library(SciDataReportR)
```

See
[`help("SciDataReportR-deprecated")`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
for other function names. Check the help page for the function you’re
using before changing an argument. For example, `group_var` identifies
the grouping variable in
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md),
while
[`PlotZScore()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotZScore.md)
uses `TargetVar`.

A missing function and a renamed argument need different fixes. Check
the installed version and the public names it provides before editing a
working analysis.

``` r

packageVersion("SciDataReportR")
```

    ## [1] '23.0.0'

``` r

vars_Functions <- c("PlotZScore", "PlotBetaProfile", "PlotGroupProfiles")
setNames(vars_Functions %in% getNamespaceExports("SciDataReportR"), vars_Functions)
```

    ##        PlotZScore   PlotBetaProfile PlotGroupProfiles 
    ##              TRUE              TRUE             FALSE

## Forest plots

Use `PlotForestFromTable(results, p_size = 2)` in new scripts. The older
spelling `plotForestFromTable(results, pSize = 2)` still works. R is
case sensitive, so update the function name and the argument together.

## Changes to group and categorical plots

Use `PlotCategoricalDistributions(df_All, Output = "data")` for a
frequency table in place of `InspectCategoricalSummary()`. Percentages
range from 0 to 100 and include missing observations. The previous list
of summary and plot objects is no longer returned. Omit `Output` to draw
the stacked bars.

`PlotGroupProfiles()` is now internal. Existing fitted models still
provide their centre profiles. Use
[`PlotGroupHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotGroupHeatmap.md)
for a heatmap of group means or medians.

## Common argument changes

| Function | Older argument | Current argument |
|----|----|----|
| [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md) | `DataFrame`, `CompVariable`, `Variables` | `data`, `group_var`, `variables` |
| [`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md) | `Covariates`, `pDigits` | `covariates`, `p_digits` |
| [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md) | `xVars`, `yVars`, `covars` | `predictor_vars`, `outcome_vars`, `covariates` |
| [`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md) | `VarsToReduce`, `minThresh`, `numComponents` | `variables`, `variance_threshold`, `n_components` |
| [`PCA_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Project.md) | `VarsToReduce` | `variables` |
| [`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md), [`Merge_Detail()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Detail.md) | `TopN` | `top_n` |
| [`Codebook_MakeDictionary()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_MakeDictionary.md) | `DataFrame`, `numdecimals` | `data`, `digits` |

## Changes in version 23

The argument positions and defaults in this table are unchanged. Use one
spelling per argument. For example, use `standardize = TRUE` to fit the
same model you previously fit with `Standardize = TRUE`. The names of
the columns in your results have not changed.

| Function | Older argument | Current argument |
|----|----|----|
| [`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md) | `Title` | `title` |
| [`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md) | `Title` | `title` |
| [`Biomarker_EvaluatePerformance()`](https://rdastgh1.github.io/SciDataReportR/reference/Biomarker_EvaluatePerformance.md) | `PositiveLevel`, `OutcomeType`, `Verbose` | `positive_level`, `outcome_type`, `verbose` |
| [`Biomarker_ScreenPerformance()`](https://rdastgh1.github.io/SciDataReportR/reference/Biomarker_ScreenPerformance.md) | `PositiveLevel`, `OutcomeType` | `positive_level`, `outcome_type` |
| [`Cluster_PlotNoveltyCalibration()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotNoveltyCalibration.md) | `ReturnData` | `return_data` |
| [`Dataset_ExploreComparison()`](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_ExploreComparison.md) | `Title` | `title` |
| [`FeatureSet_AnalyzeGSEA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeGSEA.md) | `nperm` | `n_perm` |
| [`KeepEnv()`](https://rdastgh1.github.io/SciDataReportR/reference/KeepEnv.md) | `Quiet` | `quiet` |
| [`Survival_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/Survival_Analyze.md) (formerly [`MakeCoxRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)) | `Standardize`, `ReturnModels` | `standardize`, `return_models` |
| [`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md) | `Standardize`, `ReturnModels` | `standardize`, `return_models` |
| [`Merge_ExploreValidation()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_ExploreValidation.md) | `Title` | `title` |
| [`MultivariableRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MultivariableRegressionTable.md) | `Standardize` | `standardize` |
| [`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md) | `SuppressWarnings` | `suppress_warnings` |
| [`PCA_Plot()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Plot.md) | `Title` | `title` |
| [`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md) | `pSize` | `p_size` |
| [`PlotGroupBoxplot()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotGroupBoxplot.md) | `GroupLabel`, `Palette`, `YLabel`, `BaseSize` | `group_label`, `palette`, `y_label`, `base_size` |
| [`PlotSpiderChart()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSpiderChart.md) | `Palette`, `PointSize`, `PlotTitle` | `palette`, `point_size`, `plot_title` |
| [`PlotTimeSwimmer()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotTimeSwimmer.md) | `SortBy`, `TimeUnit`, `PointSize`, `BaseSize` | `sort_by`, `time_unit`, `point_size`, `base_size` |
| [`PlotVolcanoEffects()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotVolcanoEffects.md) | `OutcomeType`, `ColorBy` | `outcome_type`, `color_by` |
| [`RCI_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/RCI_Project.md) | `Object` | `object` |

## Results to check when rerunning an analysis

- **Participant IDs.**
  [`Merge_SafeMerge()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_SafeMerge.md)
  treats `"001"` and `"1"` as different IDs. Check unmatched records
  before choosing a parser. If leading zeros were lost on import, read
  the ID columns again as text.
- **Binary variables.** `GetBinaryVars(data, Revalued = FALSE)` counts
  observed values. To reproduce the previous selection use
  `count_missing = TRUE`.
- **Visit labels.** When follow-ups have names such as `CRP_March`, use
  `BaselineVisit = "BL"` and
  `visit_map = list(CRP = c(BL = "CRP_BL", March = "CRP_March"))` in
  [`RCI_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/RCI_CreateObject.md).
  Omit the two specifier arguments.
- **Clinical outcomes.** For numeric binary outcomes coded 2 and 10, the
  default positive level is now 10. Specify `positive_level = 2` to
  count 2 as positive. For a marker where lower values indicate disease,
  set `raw_direction = "lower"` in
  [`Biomarker_EvaluatePerformance()`](https://rdastgh1.github.io/SciDataReportR/reference/Biomarker_EvaluatePerformance.md).
- **Repeated measurements.** Compare `Coverage$Observed` with
  `Coverage$Measurements` to see how many observations were lost because
  a group or covariate was missing. Both input formats now require two
  time points. For transition plots, select the axis that defines the
  order of visits. Resolve ties before plotting.

## Compare the results

This example uses the older argument names once to show the warning.
`lifecycle` normally limits how often you see the same warning.

``` r

df_Previous <- withr::with_options(
  list(lifecycle_verbosity = "warning"),
  Codebook_MakeDictionary(DataFrame = mtcars, numdecimals = 2)
)
```

    ## Warning: The `DataFrame` argument of `Codebook_MakeDictionary()` is deprecated as of
    ## SciDataReportR 19.15.0.
    ## ℹ Please use the `data` argument instead.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## Warning: The `numdecimals` argument of `Codebook_MakeDictionary()` is deprecated as of
    ## SciDataReportR 19.15.0.
    ## ℹ Please use the `digits` argument instead.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

``` r

df_Current <- Codebook_MakeDictionary(data = mtcars, digits = 2)
identical(df_Previous, df_Current)
```

    ## [1] TRUE

## Check an existing script

To stop at a deprecated call while reviewing a script, temporarily set
`lifecycle_verbosity` to `"error"`. The option below applies only to the
code inside `with_options()`.

``` r

withr::with_options(list(lifecycle_verbosity = "error"), {
  correlations <- PlotCorrelationsHeatmap(
    data = mtcars,
    predictor_vars = c("hp", "wt"),
    outcome_vars = "mpg"
  )
  round(correlations$Unadjusted$p, 4)
})
```

    ##    mpg
    ## hp   0
    ## wt   0

## Function names in version 23

If a call from version 22 fails, search for its name below. The table
covers the clinical reporting and feature analysis functions. Check the
arguments and the object returned by the new function before replacing
calls throughout a script. Rerun one analysis and compare the sample
size, reference group, estimate and confidence interval.

For example,
[`MakeCoxRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md)
still works. Use
[`Survival_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/Survival_Analyze.md)
with `method = "cox"` for the same model. [Survival
analysis](https://rdastgh1.github.io/SciDataReportR/articles/survival-analysis.md)
also shows how to estimate survival probabilities and plot the curves.
For repeated measurements,
[`FitLongitudinalMixedModels()`](https://rdastgh1.github.io/SciDataReportR/reference/FitLongitudinalMixedModels.md)
replaces
[`AnalyzeLongitudinalFeatures()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataReportR-deprecated.md).

| Version 22 | Where to look in version 23 |
|----|----|
| `AddToCodebook()` | [`Codebook_AddVariable()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_AddVariable.md) |
| `AnalyzeFeatureDifferentialAbundance()` | [`DifferentialAbundance_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/DifferentialAbundance_Analyze.md) |
| `AnalyzeFeatureMediation()` | [`Mediation_AnalyzeFeatures()`](https://rdastgh1.github.io/SciDataReportR/reference/Mediation_AnalyzeFeatures.md) |
| `AnalyzeFeatureModuleTraits()` | Use module eigengenes as predictors in your regression model. |
| `AnalyzeFeatureSetGSEA()` | [`FeatureSet_AnalyzeGSEA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeGSEA.md) |
| `AnalyzeFeatureSetORA()` | [`FeatureSet_AnalyzeORA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeORA.md) |
| `AnalyzeFeatureSetOutcomes()` | [`FeatureSet_AnalyzeOutcomes()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeOutcomes.md) |
| `AnalyzeJointFeatureMediation()` | [`Mediation_AnalyzeJointFeatures()`](https://rdastgh1.github.io/SciDataReportR/reference/Mediation_AnalyzeJointFeatures.md) |
| `AnalyzePCASignature()` | Check the loadings and scoring method in [`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md) before reusing a signature. |
| `AnnotateFeatureSignatures()` | [`FeatureSet_AnnotateSignatures()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnnotateSignatures.md) |
| `ApplyNormativeTScores()` | [`NormativeTScore_Apply()`](https://rdastgh1.github.io/SciDataReportR/reference/NormativeTScore_Apply.md) |
| `CalcPEERObj()` | [`PEER_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PEER_CreateObject.md) |
| `calculate_pathway_results()` | Review the pathway analysis in MetabolomicsAnalyzeR. |
| `CalculatePathwayLimits()` | Use [`AssemblePlots()`](https://rdastgh1.github.io/SciDataReportR/reference/AssemblePlots.md) with `CommonLimits`. |
| `CalculatePathwayOverlap()` | [`Pathway_CalculateOverlap()`](https://rdastgh1.github.io/SciDataReportR/reference/Pathway_CalculateOverlap.md) |
| `CodebookMergeApp()` | [`Codebook_MergeApp()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_MergeApp.md) |
| `CombineCodebooks()` | Review conflicts in [`Codebook_Merge()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_Merge.md) before using the merged codebook. |
| `CompareAnalysisResults()` | Match estimates by variable and effect scale. Check sample sizes and unmatched rows. |
| `CompareDatasets()` | [`Dataset_Compare()`](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_Compare.md) |
| `CompareFeatureGroups()` | Choose the test for the study design. For two independent groups, consider [`stats::t.test()`](https://rdrr.io/r/stats/t.test.html). |
| `CompareTwoVisitChanges()` | Pair the visits with [`PrepareVisitChanges()`](https://rdastgh1.github.io/SciDataReportR/reference/PrepareVisitChanges.md) and model the changes separately. |
| `ComputeModuleFeatureSetEnrichment()` | [`WGCNA_ComputeModuleFeatureSetEnrichment()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_ComputeModuleFeatureSetEnrichment.md) |
| `CreateAnomalyReviewQueue()` | [`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md) |
| `createBinaryMapping()` | [`CreateBinaryMapping()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateBinaryMapping.md) |
| `CreateDataAnomalyReport()` | [`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md) |
| `createFacetLabels()` | Internal. Use the labels attached to the variables. |
| `CreateFeatureSetScoreObj()` | [`FeatureSet_CreateScoreObject()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_CreateScoreObject.md) |
| `CreateMCAObject()` | [`MCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/MCA_CreateObject.md) |
| `CreateMScoreObject()` | [`MScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/MScore_CreateObject.md) |
| `CreateNormativeTScoreModel()` | [`NormativeTScore_CreateModel()`](https://rdastgh1.github.io/SciDataReportR/reference/NormativeTScore_CreateModel.md) |
| `CreatePathwayPlot_KT()` | See `MetabolomicsAnalyzeR::PlotPathway_KT()`. |
| `CreatePCAObject()` | [`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md) |
| `CreateRCIObject()` | [`RCI_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/RCI_CreateObject.md) |
| `CreateTSNEObj()` | [`TSNE_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/UMAP_CreateObject.md) |
| `CreateUMAPObj()` | [`UMAP_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/UMAP_CreateObject.md) |
| `CreateVariableTypesTemplate()` | [`Codebook_CreateTemplate()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_CreateTemplate.md) |
| `CreateWGCNAObj()` | [`WGCNA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_CreateObject.md) |
| `CreateZScoreObject()` | [`ZScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_CreateObject.md) |
| `DeriveFreesurferVolumes()` | Moved to BHP Utilities. |
| `DetectDataAnomalies()` | [`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md) |
| `DetectLongitudinalAnomalies()` | [`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md) |
| `DiagnosticLikelihoodRatioTable()` | [`DiagnosticLR_CreateTable()`](https://rdastgh1.github.io/SciDataReportR/reference/DiagnosticLR_CreateTable.md) |
| `EvaluateBiomarkerPerformance()` | [`Biomarker_EvaluatePerformance()`](https://rdastgh1.github.io/SciDataReportR/reference/Biomarker_EvaluatePerformance.md) |
| `ExploreDataAnomalies()` | [`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md) |
| `ExploreDatasetComparison()` | [`Dataset_ExploreComparison()`](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_ExploreComparison.md) |
| `ExploreMergeValidation()` | [`Merge_ExploreValidation()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_ExploreValidation.md) |
| `ExportAnomalyReviewQueue()` | [`Anomaly_ExportReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_ExportReviewQueue.md) |
| `ExtractPCAComponentSummary()` | [`PCA_ExtractComponentSummary()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_ExtractComponentSummary.md) |
| `FitFeatureRegressions()` | Use [`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md). Check predictor scaling, complete cases and FDR scope. |
| `FormatLeadingEdgeMembers()` | [`FeatureSet_FormatLeadingEdgeMembers()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_FormatLeadingEdgeMembers.md) |
| `FormattedDataDictionary()` | [`Codebook_FormattedDictionary()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_FormattedDictionary.md) |
| `getBinaryVars()` | [`GetBinaryVars()`](https://rdastgh1.github.io/SciDataReportR/reference/VariableSelection.md) |
| `getCatVars()` | [`GetCatVars()`](https://rdastgh1.github.io/SciDataReportR/reference/VariableSelection.md) |
| `getNumVars()` | [`GetNumVars()`](https://rdastgh1.github.io/SciDataReportR/reference/VariableSelection.md) |
| `ImportAnomalyReviewDecisions()` | [`Anomaly_ImportReviewDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_ImportReviewDecisions.md) |
| `InspectCategoricalSummary()` | Use [`PlotCategoricalDistributions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCategoricalDistributions.md) with `Output = "data"`. |
| `MakeDataDictionary()` | [`Codebook_MakeDictionary()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_MakeDictionary.md) |
| `merge_detail()` | [`Merge_Detail()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Detail.md) |
| `merge_summary_table()` | [`Merge_SummaryTable()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_SummaryTable.md) |
| `MergeCodebooks()` | [`Codebook_Merge()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_Merge.md) |
| `MergeFragmentedRecords()` | [`Merge_FragmentedRecords()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_FragmentedRecords.md) |
| `PlotCatInteractionEffectsMatrix()` | Use [`PlotInteractionEffectsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotInteractionEffectsMatrix.md) and check the interaction test. |
| `PlotDataAnomalyTrajectories()` | [`Anomaly_PlotTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_PlotTrajectories.md) |
| `PlotDatasetComparison()` | Use `$Plots` from [`Dataset_Compare()`](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_Compare.md). |
| `PlotDiagnosticLRForest()` | [`DiagnosticLR_PlotForest()`](https://rdastgh1.github.io/SciDataReportR/reference/DiagnosticLR_PlotForest.md) |
| `PlotDiagnosticLRHeatmap()` | [`DiagnosticLR_PlotHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/DiagnosticLR_PlotHeatmap.md) |
| `PlotFeatureDifferentialAbundance()` | Use `$Plot` or `$Plots` from [`DifferentialAbundance_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/DifferentialAbundance_Analyze.md). |
| `PlotFeatureModuleTraitHeatmap()` | [`WGCNA_PlotModuleTraitHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_PlotModuleTraitHeatmap.md) |
| `PlotFeatureWGCNADendrogram()` | [`WGCNA_PlotDendrogram()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_PlotDendrogram.md) |
| `PlotFeatureWGCNASoftThreshold()` | [`WGCNA_PlotSoftThreshold()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_PlotSoftThreshold.md) |
| `PlotMergeValidation()` | [`Merge_PlotValidation()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_PlotValidation.md) |
| `PlotNumInteractionEffectsMatrix()` | Use [`PlotInteractionEffectsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotInteractionEffectsMatrix.md) and check the simple slopes. |
| `PlotPathway_KT()` | See `MetabolomicsAnalyzeR::PlotPathway_KT()`. |
| `PlotPathwayEnrichment()` | [`Pathway_PlotEnrichment()`](https://rdastgh1.github.io/SciDataReportR/reference/Pathway_PlotEnrichment.md) |
| `PlotPathwayOverlapNetwork()` | [`Pathway_PlotOverlapNetwork()`](https://rdastgh1.github.io/SciDataReportR/reference/Pathway_PlotOverlapNetwork.md) |
| `plotPCA()` | [`PCA_Plot()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Plot.md) |
| `plotSigAssociations()` | [`PlotSigAssociations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSigAssociations.md) |
| `plotSigCorrelations()` | [`PlotSigCorrelations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSigCorrelations.md) |
| `plotSigInteractions()` | [`PlotSigInteractions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSigInteractions.md) |
| `PlotVolcanoPanels()` | Pass the individual plots to [`AssemblePlots()`](https://rdastgh1.github.io/SciDataReportR/reference/AssemblePlots.md). |
| `PrepNumericData()` | Internal. Check that columns supplied to a correlation analysis are numeric. |
| `ProjectFeatureSetScores()` | [`FeatureSet_ProjectScores()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_ProjectScores.md) |
| `ProjectPCA()` | [`PCA_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Project.md) |
| `ProjectPEER()` | [`PEER_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/PEER_Project.md) |
| `ProjectRCI()` | [`RCI_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/RCI_Project.md) |
| `ProjectUMAP()` | [`UMAP_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/UMAP_Project.md) |
| `ProjectZScore()` | [`ZScore_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_Project.md) |
| `removeString()` | [`RemoveString()`](https://rdastgh1.github.io/SciDataReportR/reference/GeneralUtilities.md) |
| `ReplaceMissingCode()` | Check the other recoding instructions before using [`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md). |
| `ReValueFactors()` | Check level ordering and recode delimiters in [`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md). |
| `reverseFactorLevels()` | [`ReverseFactorLevels()`](https://rdastgh1.github.io/SciDataReportR/reference/GeneralUtilities.md) |
| `safe_merge()` | [`Merge_SafeMerge()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_SafeMerge.md) |
| `SaveDataAnomalyExplorer()` | [`Anomaly_SaveExplorer()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SaveExplorer.md) |
| `ScreenBiomarkerPerformance()` | [`Biomarker_ScreenPerformance()`](https://rdastgh1.github.io/SciDataReportR/reference/Biomarker_ScreenPerformance.md) |
| `SummarizeAnomalyDecisions()` | [`Anomaly_SummarizeDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SummarizeDecisions.md) |
| `UpdateCodebook()` | [`Codebook_Update()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_Update.md) |
| `UpdateDataDictionary()` | Use [`Codebook_Update()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_Update.md) with `RemoveMissing = FALSE` to retain unmeasured variables. |
| `ValidateMerge()` | [`Merge_Validate()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md) |
| `windsorize()` | [`Winsorize()`](https://rdastgh1.github.io/SciDataReportR/reference/Winsorize.md) |

## Reproducibility
