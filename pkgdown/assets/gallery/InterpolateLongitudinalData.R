library(SciDataReportR)
library(dplyr)
set.seed(2024)
df_Visits <- expand.grid(ID = 1:30, Visit = 0:3)
n <- nrow(df_Visits)
baseline <- rnorm(30, 72, 6)
trend <- rnorm(30, 0, 1.5)
df_Visits <- df_Visits %>%
  mutate(
    Day = 90 * Visit + ifelse(Visit == 0, 0, sample(-18:18, n, replace = TRUE)),
    VisitDate = as.Date("2024-01-01") + 2 * ID + Day,
    Pulse = round(baseline[ID] + trend[ID] * Visit + rnorm(n, sd = 3)),
    Ferritin = round(exp(4 + rnorm(30, sd = 0.25)[ID] + rnorm(n, sd = 0.1))),
    Fatigue = as.integer(rnorm(30)[ID] + rnorm(n) > 0.5),
    Symptoms = factor(Fatigue, labels = c("No fatigue", "Fatigue"))
  ) %>%
  filter(!(Visit == 2 & ID %% 7 == 0))
df_Visits$Ferritin[df_Visits$ID == 5 & df_Visits$Visit == 1] <- 450
df_Visits$Ferritin[df_Visits$ID == 8 & df_Visits$Visit == 2] <- NA
df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == 2] <- 108
df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == 3] <- 48
attr(df_Visits$Day, "label") <- "Days since baseline"
attr(df_Visits$Pulse, "label") <- "Resting pulse (beats/min)"
attr(df_Visits$Ferritin, "label") <- "Ferritin (ng/mL)"
result <- InterpolateLongitudinalData(
  df_Visits, id_var = "ID", time_var = "Day", variables = "Pulse",
  target_times = 135, time_unit = "days", method = "linear", max_gap = 130,
  plot_variables = "Pulse", plot_participants = "1"
)
result$Plots$Trajectories[[1]]
