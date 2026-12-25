library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
PlotSplitViolin(df_All, Var = "Ab_42", group_var = "Diagnosis")
