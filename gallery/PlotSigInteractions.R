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
plots <- PlotSigInteractions(df_All, fit, PVar = "PValue", adjust = FALSE, standardize = FALSE)
names(plots)
plots[["IL_5__age"]]
