library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
fit <- PlotPointCorrelationsHeatmap(
  data = df_All, CatVars = c("Diagnosis", "sex"),
  ContVars = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7"), fdr_scope = "per_predictor"
)
fit$BinaryMapping
fit$FDRCorrected$plot
