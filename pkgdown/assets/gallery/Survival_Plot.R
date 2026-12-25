library(SciDataReportR)
df_Lung <- survival::lung
df_Lung$event <- df_Lung$status == 2
df_Lung$sex <- factor(df_Lung$sex, levels = 1:2, labels = c("Male", "Female"))
attr(df_Lung$time, "label") <- "Follow-up (days)"
attr(df_Lung$sex, "label") <- "Sex"
km <- Survival_Analyze(df_Lung, "time", "event", method = "kaplan_meier",
  group_var = "sex", log_rank = TRUE)
Survival_Plot(km, show_log_rank = TRUE)
