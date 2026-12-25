library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Labs <- subset(SampleVariableTypes, Category == "Lab Measures")$Variable
fit <- PlotInteractionEffectsMatrix(
  df_All, interVar = "sex", fdr_scope = "matrix",
  predictor_vars = "age", outcome_vars = vars_Labs
)
df_Interactions <- subset(fit$Results, Term == "Interaction")
df_Interactions <- df_Interactions[order(df_Interactions$PValue), ]
df_Review <- subset(df_Interactions, PValue < 0.05)
df_Review[c("OutcomeLabel", "N", "PValue", "PValueFDR")]
PlotInteractionEffectsContinuous(
  df_All, interVar = "sex", outcome_var = "C_Reactive_Protein", predictor_var = "age",
  adjust = FALSE,
  interaction_results = subset(df_Interactions, Outcome == "C_Reactive_Protein")
)
