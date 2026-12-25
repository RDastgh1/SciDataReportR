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
add_biomarker_values(BiomarkerScreen$Plots$Heatmap)
