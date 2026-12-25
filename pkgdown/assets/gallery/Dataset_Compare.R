library(SciDataReportR)
df_Old <- data.frame(
  ParticipantID = 1:5, Ab_42 = c(30, 42, 37, 49, 51),
  Visit = rep("Baseline", 5)
)
df_New <- data.frame(
  ParticipantID = 2:6, Ab_42 = c(42, 39, 49, 51, 55),
  CollectionYear = rep(2025, 5)
)
comparison <- Dataset_Compare(df_Old, df_New, keys = "ParticipantID")
comparison$Summary
comparison$ModifiedValues
comparison$Plots$StructureChanges
