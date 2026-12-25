library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Clinical <- c("Diagnosis", "Genotype", "sex")
PlotCategoricalDistributions(df_All, vars_Clinical)
PlotCategoricalDistributions(df_All, vars_Clinical, Output = "data")
