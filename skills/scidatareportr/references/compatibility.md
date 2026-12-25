# Current API compatibility guide

Use current names in all new code. The generated API reference identifies every argument explicitly marked deprecated in its Rd source; this guide highlights the legacy interfaces most likely to appear in older examples.

| Current function | Use now | Do not use in new code |
| --- | --- | --- |
| `RevalueData()` | `data`, `codebook` | `DatatoRevalue`, `VarTypes` |
| `MakeComparisonTable()` | `data`, `group_var`, `variables`, `covariates`, `value_digits`, `p_digits`, `effect_size_digits` | `DataFrame`, `CompVariable`, `Variables`, `Covariates`, `ValueDigits`, `pDigits`, `EffectSizeDigits` |
| `PlotCorrelationsHeatmap()` | `data`, `predictor_vars`, `outcome_vars`, `covariates`, `TreatOrdinalAs` | `Data`, `xVars`, `yVars`, `covars`, `Ordinal` |
| `MakeUnivariateRegressionTable()` | `data`, `outcome_vars`, `predictor_vars`, `covariates` | `Data`, `OutcomeVars`, `PredictorVars`, `Covars` |
| `MultivariableRegressionTable()` | `data`, `outcome_vars`, `predictor_vars`, `covariates` | `Data`, `OutcomeVars`, `PredictorVars`, `Covars` |
| `PlotContinuousDistributions()` / `PlotMissingData()` | `data`, `variables` | `DataFrame`, `Variables` |
| `CreateSummaryTable()` | `data`, `variables`, `digits`, `TreatOrdinalAs` | `Data`, `Variables`, `numdecimals`, `Ordinal` |

## Deprecated names

Use the current name in new code. The older names remain callable.

| Deprecated | Use instead |
| --- | --- |
| `%!in%` | `%notin%` |
| `BuildFeatureWGCNA()` | `WGCNA_CreateObject()` |
| `CalcMScore()` | `MScore_CreateObject()` |
| `CalcZScore()` | `ZScore_CreateObject()` |
| `CreateMCATable()` | `MCA_CreateObject()` |
| `CreateNormativeTScores()` | `NormativeTScore_CreateModel()` |
| `CreatePCATable()` | `PCA_CreateObject()` |
| `CreateSOMClusterModel()` | `CreateClusterModel_SOM_MClust()` |
| `CreateZScorePlot()` | `PlotZScore()` |
| `ZScore_Plot()` | `PlotZScore()` |
| `Make_DataDictionary()` | `Codebook_MakeDictionary()` |
| `Pipeline_SOM_MClust()` | `CreateClusterModel_SOM_MClust()` |
| `Pipeline_SOMClust()` | `CreateClusterModel_SOM_MClust()` |
| `plotForestFromTable()` | `PlotForestFromTable()` |
| `Project_SOMClust()` | `Cluster_Project()` |
| `Project_ZScore()` | `ZScore_Project()` |
| `ProjectSOMCluster()` | `Cluster_Project()` |
| `UnivariateRegressionTable()` | `MakeUnivariateRegressionTable()` |

## Retired functions

- Use `Codebook_Update(data, codebook, RemoveMissing = FALSE)` to keep unused entries. The updated codebook is in `UpdatedCodebook`.
- For older comma-separated recodes, check the mappings before using `RevalueData(data, codebook, splitchar = ",")$RevaluedData`. This also applies types, labels and missing codes.
- Use `SOM_ScreenGrid()` to review map sizes. Check model support separately in the fit table.
