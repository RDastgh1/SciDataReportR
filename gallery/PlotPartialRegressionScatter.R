library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
result <- PlotPartialRegressionScatter(df_All, IndepVar = "age",
  DepVar = "AXL", covariates = "Adiponectin")
result$plot
