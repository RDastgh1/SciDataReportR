library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

mca <- MCA_CreateObject(
  df_All,
  variables = c("Diagnosis", "Genotype")
)

# Variance explained by MCA dimensions
mca$p_scree
