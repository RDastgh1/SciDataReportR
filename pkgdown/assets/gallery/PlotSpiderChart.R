library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Selected <- c("tau", "p_tau", "IL_16", "Vitronectin", "Ab_42", "Creatine_Kinase_MB")
PlotSpiderChart(
  df_All, variables = vars_Selected, group_var = "Diagnosis",
  ShowPoints = TRUE, AxisLabelSize = 10
)
