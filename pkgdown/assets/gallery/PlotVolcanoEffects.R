library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Labs <- subset(SampleVariableTypes, Category == "Lab Measures")$Variable
volcano <- PlotVolcanoEffects(
  data = df_All, predictor_vars = vars_Labs, outcome_var = "Diagnosis",
  outcome_type = "categorical", Format = "directional", PVar = "PValueFDR",
  LabelMode = "top_n", top_n = 4, codebook = SampleVariableTypes
)
unique(volcano$ResultsTable[c("Group2Level", "Group1Level")])
volcano$RawPPlot +
  ggplot2::labs(title = NULL, x = "Impaired minus control (overall SD)",
                y = "-log10(raw p-value)", colour = "BH-adjusted p < 0.05")
