library(SciDataReportR)
set.seed(41)
severity <- rnorm(180)
df_Symptoms <- data.frame(
  Fatigue = severity + rnorm(180) > 0,
  Dizziness = severity + rnorm(180) > 0.4,
  Headache = rnorm(180) > 0.5,
  Palpitations = severity + rnorm(180) > 0.8,
  Nausea = rnorm(180) > 1,
  Breathlessness = severity + rnorm(180) > 0.7
)
df_Symptoms[] <- lapply(df_Symptoms, factor, levels = c(FALSE, TRUE),
                        labels = c("Absent", "Present"))
fit <- PlotPhiHeatmap(df_Symptoms, CatVars = names(df_Symptoms), triangle = "upper")
fit$BinaryMapping
fit$FDRCorrected$plot
