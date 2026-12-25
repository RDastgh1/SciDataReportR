library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
table(df_All$Genotype, useNA = "ifany")
df_Genotypes <- dplyr::filter(df_All, Genotype != "E2E2")
vars_Lipoproteins <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
vars_Panel <- c(vars_Lipoproteins, "Ab_42", "tau", "p_tau")
table(df_Genotypes$Genotype, df_Genotypes$Diagnosis)
table(df_Genotypes$Genotype, df_Genotypes$sex)
screen <- PlotPairwiseMiningMatrix(
  data = df_Genotypes, group_var = "Genotype",
  variables = c(vars_Panel, "Diagnosis", "sex"),
  Referent = "E3E3", adjust_scope = "matrix", star_p = "adjusted"
)
patchwork::wrap_plots(
  screen$Plots$Continuous +
    ggplot2::guides(fill = ggplot2::guide_colourbar(title = "Difference\n(E3E3 SD, absolute)")),
  screen$Plots$Categorical +
    ggplot2::guides(fill = ggplot2::guide_colourbar(title = "Cramer's V")),
  ncol = 1, heights = c(3, 1)
)
