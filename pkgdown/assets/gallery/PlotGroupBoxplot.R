library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Selected <- c("tau", "p_tau", "IL_16", "Vitronectin", "Ab_42", "Creatine_Kinase_MB")
PlotGroupBoxplot(
  df_All, group_var = "Diagnosis", variables = vars_Selected,
  Scale = TRUE, FillTitle = "Biomarker", group_label = "none"
)
