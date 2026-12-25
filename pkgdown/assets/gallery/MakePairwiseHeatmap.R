library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
table(df_All$Genotype, useNA = "ifany")
df_Genotypes <- dplyr::filter(df_All, Genotype != "E2E2")
vars_Lipoproteins <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
vars_Panel <- c(vars_Lipoproteins, "Ab_42", "tau", "p_tau")
heatmap <- MakePairwiseHeatmap(
  df_Genotypes, group_var = "Genotype", variables = vars_Panel,
  Referent = "E3E3", adjust_method = "fdr", adjust_scope = "matrix"
)
heatmap$Plot +
  ggplot2::labs(x = "APOE genotype compared with E3E3") +
  ggplot2::theme(axis.title.x = ggplot2::element_text())
