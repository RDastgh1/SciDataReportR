library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
fit <- PlotAnovaRelationshipsMatrix(
  data = df_All, CatVars = c("Diagnosis", "sex"),
  ContVars = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7"), covariates = "age",
  fdr_scope = "per_outcome"
)
fit$FDRCorrected$plot
