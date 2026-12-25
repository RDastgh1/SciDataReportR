library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Panel <- c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                "Adiponectin", "Leptin", "Fibrinogen", "MMP7",
                "MCP_1", "Resistin", "IL_6", "IL_8")
comparison <- MakeComparisonTable(df_All, "Diagnosis", vars_Panel)
Plot2GroupStats(
  comparison, x_axis = "signed_effect", PVar = "PValueFDR",
  VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory"
)$plot
