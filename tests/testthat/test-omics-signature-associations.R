test_that("omics PCA preserves participant order and fitted projection parameters", {
  set.seed(451)
  df_Data <- data.frame(id = seq_len(100), x = rnorm(100), y = rnorm(100), z = rnorm(100))
  for (rotation in c("none", "varimax")) {
    pca <- PCA_CreateObject(df_Data, variables = c("x", "y", "z"), Mode = "omics",
                           backend = "prcomp", rotate = rotation, n_components = 2)
    expect_identical(as.integer(pca$CombinedData$id), df_Data$id)
    projected <- PCA_Project(df_Data, PCAInput = pca, require_all_vars = TRUE)
    expect_equal(as.matrix(projected$Scores), as.matrix(pca$Scores),
                 tolerance = 1e-6, ignore_attr = TRUE)
    expect_error(PCA_Project(df_Data[, names(df_Data) != "x"], PCAInput = pca,
                            require_all_vars = TRUE), "Missing fitted")
  }
})

test_that("selected association plots use heatmap inference and group labels", {
  set.seed(452)
  df_Data <- data.frame(x = rnorm(80), other = rnorm(80), group = factor(rep(c("A", "B"), 40)))
  df_Data$y <- df_Data$x + rnorm(80, sd = 0.1)
  attr(df_Data$x, "label") <- "Feature label"
  attr(df_Data$group, "label") <- "Clinical group"
  heatmap <- PlotCorrelationsHeatmap(df_Data, predictor_vars = c("x", "other"), outcome_vars = "y")
  plots <- PlotSigCorrelations(df_Data, heatmap, selected_pairs = data.frame(XVar = "x", YVar = "y"), group_var = "group")
  expect_length(plots, 1)
  expect_equal(plots[[1]]$labels$x, "Feature label")
  expect_equal(plots[[1]]$labels$colour, "Clinical group")
  expect_s3_class(ggplot2::ggplot_build(plots[[1]]), "ggplot_built")
})
