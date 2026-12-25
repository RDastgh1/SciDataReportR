library(SciDataReportR)
set.seed(1)

# `site` comes from both sources and disagrees, leaving a site.x/site.y pair
df_Left <- data.frame(
  id = 1:50,
  site = sample(c("A", "B"), 50, replace = TRUE),
  x = rnorm(50)
)
df_Right <- data.frame(
  id = c(1:45, 101:105),
  site = sample(c("A", "B"), 50, replace = TRUE),
  y = rnorm(50)
)
df_Merged <- merge(df_Left, df_Right, by = "id")

validation <- Merge_Validate(df_Left, df_Right, df_Merged, keys = "id")

diagnostics <- Merge_PlotValidation(
  validation,
  Plot = "All",
  interactive = FALSE
)

# Merge-check status, key coverage, join audit, agreement, and conflicts
diagnostics$Coverage
