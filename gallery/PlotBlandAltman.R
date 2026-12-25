library(SciDataReportR)
set.seed(41)
# Device B reads about 2 units higher than device A.
truth <- rnorm(80, mean = 100, sd = 15)
df_Methods <- data.frame(
  DeviceA = truth + rnorm(80, sd = 3),
  DeviceB = truth + 2 + rnorm(80, sd = 3),
  Site = rep(c("East", "West", NA, "West"), 20)
)
df_Methods$DeviceB[1] <- NA
result <- PlotBlandAltman(df_Methods, "DeviceA", "DeviceB")
result$plot

# All 79 pairs contribute, including those with missing site information.
result$Results[c("Term", "Estimate", "ConfLow", "ConfHigh", "N")]
