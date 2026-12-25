library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

PlotContinuousDistributions(
  data = df_All, variables = c("AXL", "Adiponectin"),
  Fill = "Diagnosis", FacetLabelStyle = "label_only"
)
