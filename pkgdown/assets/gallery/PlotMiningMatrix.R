library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c(
  "Ab_42", "Calbindin", "Cortisol", "Insulin",
  "Adiponectin", "Leptin", "Fibrinogen", "MMP7",
  "MCP_1", "Resistin", "IL_6", "IL_8"
)
vars_Clinical <- c("age", "sex", "Diagnosis", "Genotype")
MiningObj <- PlotMiningMatrix(
  data = df_All, predictor_vars = vars_Biomarkers,
  outcome_vars = vars_Clinical, fdr_scope = "matrix", PVar = "PValueFDR"
)
MiningObj$Unadjusted$plot
