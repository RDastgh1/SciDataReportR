library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
p_Categorical <- PlotAssociations(df_All, "Diagnosis", "Genotype")
p_Continuous <- PlotAssociations(df_All, "age", "AXL")

# Keep the subtitles short enough to fit side by side.
p_Categorical <- p_Categorical + ggplot2::labs(
  subtitle = sub(", Cramer's V", "\nCramer's V", p_Categorical$labels$subtitle, fixed = TRUE)
)
p_Continuous <- p_Continuous + ggplot2::labs(
  subtitle = sprintf("Pearson r = %.2f, p = %.3f", p_Continuous$Results$Estimate,
                     p_Continuous$Results$PValue)
)
AssemblePlots(
  list(
    "Diagnosis and genotype" = p_Categorical,
    "Age and AXL" = p_Continuous
  ),
  ncol = 2,
  CollectLegend = FALSE,
  Labels = c("A", "B")
)
