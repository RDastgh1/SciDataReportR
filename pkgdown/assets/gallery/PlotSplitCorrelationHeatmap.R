library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("AXL", "Calbindin", "Ferritin", "Adiponectin",
                     "MMP7", "MMP10", "tau", "p_tau")
fit <- PlotSplitCorrelationHeatmap(
  data = df_All, predictor_vars = vars_Biomarkers,
  split_var = "sex", split_levels = c("Female", "Male")
)
fit$FDRCorrected$plot
