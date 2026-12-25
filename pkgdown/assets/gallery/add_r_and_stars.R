library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("AXL", "Calbindin", "Ferritin", "Adiponectin",
                     "MMP7", "MMP10", "tau", "p_tau")
CorrObj <- PlotCorrelationsHeatmap(
  data = df_All,
  predictor_vars = vars_Biomarkers
)


add_r_and_stars(
  CorrObj,
  star_from = "fdr"
)
