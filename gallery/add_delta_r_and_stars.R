library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("AXL", "Calbindin", "Ferritin", "Adiponectin",
                     "MMP7", "MMP10", "tau", "p_tau")
differences <- PlotCorrelationComparisons(
  df_All, predictor_vars = vars_Biomarkers, group_var = "sex",
  reference_group = "Female", comparison_group = "Male", triangle = "upper",
  color_limits = c(-0.25, 0.25)
)
add_delta_r_and_stars(differences, star_from = "fdr")
