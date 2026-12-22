test_that("omics PCA signatures keep IDs, rotation, and projection parameters", {
  set.seed(451)
  df_Data <- data.frame(id = seq_len(100), group = factor(rep(c("A", "B"), each = 50)),
    outcome = factor(sample(c("no", "yes"), 100, TRUE), levels = c("no", "yes")),
    x = rnorm(100), y = rnorm(100), z = rnorm(100))
  for (rotation in c("none", "varimax")) {
    result <- AnalyzePCASignature(df_Data, c("x", "y", "z"), "id", "group", "A", "B", "outcome", c("RC1", "RC2"),
      rotate = rotation, numComponents = 2, selection_ids = df_Data$id[1:20])
    expect_identical(as.integer(result$Scores$id), df_Data$id)
    expect_equal(result$Metadata$SelectionOverlapN, 20)
    expect_match(result$Metadata$Interpretation, "exploratory")
    projected <- ProjectPCA(df_Data, PCAInput = result$PCA, require_all_vars = TRUE)
    expect_equal(as.matrix(projected$Scores), as.matrix(result$PCA$Scores), tolerance = 1e-6, ignore_attr = TRUE)
    expect_error(ProjectPCA(df_Data[, names(df_Data) != "x"], PCAInput = result$PCA, require_all_vars = TRUE), "Missing fitted")
  }
  df_Data$id[2] <- df_Data$id[1]
  expect_error(AnalyzePCASignature(df_Data, c("x", "y", "z"), "id", "group", "A", "B", "outcome", "RC1", numComponents = 2), "unique")
})

test_that("selected association plots use heatmap inference and group labels", {
  set.seed(452)
  df_Data <- data.frame(x = rnorm(80), other = rnorm(80), group = factor(rep(c("A", "B"), 40)))
  df_Data$y <- df_Data$x + rnorm(80, sd = 0.1)
  attr(df_Data$x, "label") <- "Feature label"
  attr(df_Data$group, "label") <- "Clinical group"
  heatmap <- PlotCorrelationsHeatmap(df_Data, predictor_vars = c("x", "other"), outcome_vars = "y")
  plots <- plotSigCorrelations(df_Data, heatmap, selected_pairs = data.frame(XVar = "x", YVar = "y"), group_var = "group")
  expect_length(plots, 1)
  expect_equal(plots[[1]]$labels$x, "Feature label")
  expect_equal(plots[[1]]$labels$colour, "Clinical group")
  expect_s3_class(ggplot2::ggplot_build(plots[[1]]), "ggplot_built")
})
