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
PCA$p_scree +
  ggplot2::scale_x_discrete(breaks = paste0("PC", c(1, 20, 39, 60, 80, 100, 114))) +
  ggplot2::scale_y_continuous(labels = scales::label_percent()) +
  ggplot2::labs(x = "Component before rotation", y = "Variance explained")
