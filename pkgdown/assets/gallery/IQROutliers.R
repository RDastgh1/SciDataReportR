library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
# Assign example IDs before filtering or sorting.
df_All$ParticipantID <- sprintf("P%03d", seq_len(nrow(df_All)))
Outliers <- IQROutliers(df_All, "Ferritin", id_var = "ParticipantID")
Outliers$outlierdf
Outliers$p
if (interactive() && requireNamespace("plotly", quietly = TRUE)) {
  plotly::ggplotly(Outliers$p, tooltip = "text")
}
