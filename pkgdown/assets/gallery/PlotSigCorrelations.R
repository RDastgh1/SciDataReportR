library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
correlations <- PlotCorrelationsHeatmap(
  df_All, predictor_vars = c("tau", "Ab_42"),
  outcome_vars = "p_tau", fdr_scope = "matrix"
)
plots <- PlotSigCorrelations(df_All, correlations, PVar = "PValueFDR")
names(plots)
if (length(plots)) plots[[1]]
