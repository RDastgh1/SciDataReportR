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
complete <- vapply(df_All[vars_Biomarkers],
  function(x) all(is.finite(x)) && sd(x) > 0, logical(1))
vars_Complete <- vars_Biomarkers[complete]
index <- match(vars_Complete, SampleVariableTypes$Variable)
stopifnot(!anyDuplicated(SampleVariableTypes$Variable), !anyNA(index),
          !anyNA(SampleVariableTypes$MarkerGroup[index]))

PCA <- PCA_CreateObject(
  df_All, variables = vars_Complete,
  VariableCategories = SampleVariableTypes$MarkerGroup[index],
  variance_threshold = 0.85, rotate = "varimax"
)
PCA$LoadingHeatmap +
  ggplot2::guides(color = ggplot2::guide_legend(ncol = 3))
