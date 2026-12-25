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
panel <- PlotInteractionEffectsMatrix(
  df_All, interVar = "sex", predictor_vars = "age", outcome_vars = df_Review$Outcome
)
panel$Unadjusted$plot +
  ggplot2::theme(aspect.ratio = 3) +
  ggplot2::labs(caption = "9 of 127 interactions had raw p < 0.05. None passed FDR correction.")
