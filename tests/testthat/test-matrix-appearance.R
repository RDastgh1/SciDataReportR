test_that("ANOVA and mining use the same effect scale, symbols and axis order", {
  df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
  vars_Rows <- c("tau", "age", "Ab_42")
  vars_Columns <- c("sex", "Diagnosis")
  anova <- PlotAnovaRelationshipsMatrix(df_All, CatVars = vars_Columns,
                                         ContVars = vars_Rows, Relabel = FALSE)
  mining <- PlotMiningMatrix(df_All, outcome_vars = vars_Columns,
                              predictor_vars = vars_Rows, Relabel = FALSE)
  plots <- list(anova$Unadjusted$plot, anova$FDRCorrected$plot, mining$Unadjusted$plot)
  for (p in plots) {
    built <- ggplot2::ggplot_build(p)
    expect_equal(built$layout$panel_params[[1]]$y$get_labels(), rev(vars_Rows))
    expect_equal(built$layout$panel_params[[1]]$x$get_labels(), vars_Columns)
    expect_equal(p$theme$axis.text.x$angle, 45)
    expect_equal(p$theme$plot.background$fill, "white")
    expect_equal(p$scales$get_scales("shape")$name, "Significance")
    expect_equal(p$scales$get_scales("colour")$palette(c(0, .5, 1)),
                 plots[[1]]$scales$get_scales("colour")$palette(c(0, .5, 1)))
    expect_false(anyNA(built$data[[1]]$shape))
  }
})

test_that("the matrix legend handles optional trends and four-star results", {
  df_Test <- data.frame(stars = c("ns", "+", "*", "**", "***", "****"))
  plot <- ggplot2::ggplot(df_Test, ggplot2::aes(x = stars, y = 1)) +
    ggplot2::geom_point(ggplot2::aes(shape = ScidrMatrixBands(stars),
                                     size = ScidrMatrixBands(stars))) +
    ScidrMatrixSymbols(TRUE, 0.05)
  df_Layer <- ggplot2::ggplot_build(plot)$data[[1]]
  expect_equal(df_Layer$shape, c(16, 3, 17, 15, 18, 18))
  expect_equal(df_Layer$size, c(2, 2.7, 3.5, 4, 6, 6))
})
