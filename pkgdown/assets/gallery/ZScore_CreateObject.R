library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Selected <- c("AXL", "Adiponectin", "Ferritin", "MMP7", "tau", "p_tau")
z_obj <- ZScore_CreateObject(df_All, variables = vars_Selected)
PlotContinuousDistributions(z_obj$CombinedData, variables = z_obj$ScoreNames, ncol = 3)
