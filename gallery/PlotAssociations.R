library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
bars <- PlotAssociations(df_All, "Diagnosis", "Genotype")
bars
bars$Results[c("Test", "MinExpected", "PValue", "N")]
