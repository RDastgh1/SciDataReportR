library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

# Several predictors screened against several outcomes
urt <- MakeUnivariateRegressionTable(
  data = df_All,
  outcome_vars = c("AXL", "tau", "p_tau", "Ferritin"),
  predictor_vars = c("age", "sex", "Adiponectin", "Cortisol", "Insulin"),
  fdr_scope = "matrix"
)

PlotForestFromTable(urt)
