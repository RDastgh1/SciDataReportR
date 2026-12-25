library(SciDataReportR)
library(dplyr)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- SampleVariableTypes %>%
  filter(Category == "Lab Measures") %>%
  arrange(Subcategory, Label) %>%
  pull(Variable)

stopifnot(!anyDuplicated(vars_Biomarkers),
          all(vars_Biomarkers %in% names(df_All)))
has_missing <- vapply(df_All[vars_Biomarkers], anyNA, logical(1))
PlotMissingData(df_All, variables = vars_Biomarkers[has_missing])
