library(SciDataReportR)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Lipoproteins <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
vars_Heatmap <- c(
  vars_Lipoproteins, "tau", "p_tau", "CgA", "Osteopontin",
  "Ab_42", "Ferritin", "IL_16", "Cortisol"
)
df_Heatmap <- df_All
df_Heatmap[vars_Heatmap] <- lapply(df_Heatmap[vars_Heatmap], function(x) as.numeric(scale(x)))
group_n <- table(df_Heatmap$Genotype)

genotype_plot <- PlotGroupHeatmap(
  df_Heatmap, group_var = "Genotype", variables = vars_Heatmap,
  codebook = SampleVariableTypes, value_label = "Mean Z-score",
  cluster_rows = TRUE, cluster_columns = TRUE
)
genotype_plot +
  ggplot2::scale_y_discrete(labels = function(x) paste0(x, " (n = ", group_n[x], ")"))
