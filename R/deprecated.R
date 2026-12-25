#' Deprecated function names
#'
#' Existing scripts can still use these names. For new analyses, use the
#' function in the second column. Select its name to see the current arguments.
#'
#' @name SciDataReportR-deprecated
#' @keywords internal
#' @aliases %!in%
#' @aliases AnalyzeLongitudinalFeatures
#' @aliases MakeCoxRegressionTable
#' @aliases BuildFeatureWGCNA
#' @aliases CalcMScore
#' @aliases CalcZScore
#' @aliases CreateMCATable
#' @aliases CreateNormativeTScores
#' @aliases CreatePCATable
#' @aliases CreateSOMClusterModel
#' @aliases CreateZScorePlot
#' @aliases Make_DataDictionary
#' @aliases Pipeline_SOM_MClust
#' @aliases Pipeline_SOMClust
#' @aliases plotForestFromTable
#' @aliases ZScore_Plot
#' @aliases PlotClusterBoxplot
#' @aliases Project_SOMClust
#' @aliases Project_ZScore
#' @aliases ProjectSOMCluster
#' @aliases UnivariateRegressionTable
#' @details
#' | Deprecated | Use instead |
#' | --- | --- |
#' | `ZScore_Plot()` | [PlotZScore()] |
#' | `PlotClusterBoxplot` | [PlotGroupBoxplot()] |
#' | `%!in%` | [`%notin%`][not_in_operator] |
#' | `MakeCoxRegressionTable()` | [Survival_Analyze()] with `method = "cox"` |
#' | `AnalyzeLongitudinalFeatures()` | [FitLongitudinalMixedModels()] |
#' | `BuildFeatureWGCNA()` | [WGCNA_CreateObject()] |
#' | `CalcMScore()` | [MScore_CreateObject()] |
#' | `CalcZScore()` | [ZScore_CreateObject()] |
#' | `CreateMCATable()` | [MCA_CreateObject()] |
#' | `CreateNormativeTScores()` | [NormativeTScore_CreateModel()] |
#' | `CreatePCATable()` | [PCA_CreateObject()] |
#' | `CreateSOMClusterModel()` | [CreateClusterModel_SOM_MClust()] |
#' | `CreateZScorePlot()` | [PlotZScore()] |
#' | `Make_DataDictionary()` | [Codebook_MakeDictionary()] |
#' | `Pipeline_SOM_MClust()` | [CreateClusterModel_SOM_MClust()] |
#' | `Pipeline_SOMClust()` | [CreateClusterModel_SOM_MClust()] |
#' | `plotForestFromTable()` | [PlotForestFromTable()] |
#' | `Project_SOMClust()` | [Cluster_Project()] |
#' | `Project_ZScore()` | [ZScore_Project()] |
#' | `ProjectSOMCluster()` | [Cluster_Project()] |
#' | `UnivariateRegressionTable()` | [MakeUnivariateRegressionTable()] |
NULL

#' @export
#' @noRd
ZScore_Plot <- function(...) {
  lifecycle::deprecate_warn("23.0.0", "ZScore_Plot()", "PlotZScore()")
  PlotZScore(...)
}

#' @export
#' @noRd
PlotClusterBoxplot <- function(...) {
  lifecycle::deprecate_warn("23.0.0", "PlotClusterBoxplot()", "PlotGroupBoxplot()")
  args <- list(...)
  names(args)[names(args) == "ClusterVar"] <- "group_var"
  names(args)[names(args) == "ClusterLabel"] <- "group_label"
  do.call(PlotGroupBoxplot, args)
}

#' @noRd
#' @export
MakeCoxRegressionTable <- function(...) {
  lifecycle::deprecate_soft("23.0.0", "MakeCoxRegressionTable()", "Survival_Analyze()")
  Survival_Analyze(..., method = "cox")
}
