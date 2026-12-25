library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("Ab_42", "tau", "p_tau", "Serum_Amyloid_P", "AXL")
BiomarkerScreen <- Biomarker_ScreenPerformance(
  data = df_All, outcome_vars = "Diagnosis", biomarker_vars = vars_Biomarkers,
  covariates = "age", positive_level = "Impaired",
  AnalysisSample = "common", codebook = SampleVariableTypes
)
rows <- BiomarkerScreen$Evaluations[["Diagnosis :: Ab_42"]]$Predictions$Row
df_Common <- df_All[rows, ]
Amyloid42Result <- Biomarker_EvaluatePerformance(
  data = df_Common, outcome_var = "Diagnosis", biomarker_var = "Ab_42",
  covariates = "age", positive_level = "Impaired", raw_direction = "lower",
  codebook = SampleVariableTypes
)
Amyloid42Result$Plots$ROC
