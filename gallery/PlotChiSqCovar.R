library(SciDataReportR)
set.seed(41)
df_Study <- data.frame(
  Site = factor(rep(c("East", "West", "North"), each = 120)),
  Treatment = factor(rep(c("Active", "Placebo"), 180))
)
df_Study$Fatigue <- factor(rbinom(360, 1, 0.4))
df_Study$Headache <- factor(rbinom(360, 1, 0.25))
df_Study$Nausea <- factor(rbinom(360, 1, ifelse(df_Study$Treatment == "Active", 0.5, 0.2)))
fit <- PlotChiSqCovar(
  data = df_Study, predictor_vars = c("Site", "Treatment"),
  outcome_vars = c("Fatigue", "Headache", "Nausea")
)
fit$p_FDR
with(df_Study, table(Treatment, Nausea))
