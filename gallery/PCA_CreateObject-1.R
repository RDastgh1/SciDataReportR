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
PCA$Lollipop +
  ggplot2::theme(legend.position = "bottom", panel.spacing = grid::unit(2, "pt")) +
  ggplot2::labs(color = NULL) +
  ggplot2::guides(color = ggplot2::guide_legend(nrow = 1)) +
  ggplot2::scale_y_continuous(breaks = 0)
