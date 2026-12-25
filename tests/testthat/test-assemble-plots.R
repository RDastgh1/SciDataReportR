test_that("AssemblePlots combines categorical and continuous PlotAssociations outputs", {
  data("SampleData", package = "SciDataReportR")
  data("SampleVariableTypes", package = "SciDataReportR")

  df_Labelled <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
  p_Categorical <- PlotAssociations(df_Labelled, "Diagnosis", "Genotype")
  p_Continuous <- PlotAssociations(df_Labelled, "age", "AXL")

  actual <- AssemblePlots(
    list(
      "Diagnosis and genotype" = p_Categorical,
      "Age and AXL" = p_Continuous
    ),
    ncol = 2,
    CollectLegend = FALSE,
    Labels = c("A", "B")
  )

  expect_s3_class(p_Categorical, "ggplot")
  expect_s3_class(p_Continuous, "ggplot")
  expect_s3_class(actual, "ggplot")
})

test_that("automatic limits include the bar baseline and leave categories alone", {
  plots <- lapply(c(2, 8), function(value) {
    ggplot2::ggplot(data.frame(Group = "A", Value = value),
                    ggplot2::aes(Value, Group, fill = Value)) + ggplot2::geom_col()
  })
  original <- ggplot2::ggplot_build(plots[[1]])$layout$panel_params[[1]]$x.range
  result <- AssemblePlots(plots, CommonLimits = TRUE, ReturnMetadata = TRUE)
  expect_equal(result$CommonLimits, list(x = c(0, 8)))
  matched <- ApplyCommonLimits(plots, c("x", "fill"))
  expect_equal(matched$Limits$fill, c(2, 8))
  for (p in matched$Plots) {
    built <- ggplot2::ggplot_build(p)
    expect_equal(built$layout$panel_params[[1]]$x.range, c(-.4, 8.4))
    expect_equal(built$plot$scales$get_scales("fill")$get_limits(), c(2, 8))
  }
  expect_equal(ggplot2::ggplot_build(plots[[1]])$layout$panel_params[[1]]$x.range, original)
  expect_null(AssemblePlots(plots, ReturnMetadata = TRUE)$CommonLimits)
  expect_error(AssemblePlots(plots, CommonLimits = "y"), "continuous")
  expect_error(AssemblePlots(plots, CommonLimits = "width"), "CommonLimits")
})

test_that("sharing limits respects transformations, layers and manual zoom", {
  plots <- lapply(c(1, 10), function(v) {
    df_Values <- data.frame(X = c(v, 10 * v), Y = c(-v, v))
    ggplot2::ggplot(df_Values, ggplot2::aes(X, Y, color = X, size = X)) +
      ggplot2::geom_point() + ggplot2::scale_x_log10() +
      ggplot2::scale_color_viridis_c(trans = "log10")
  })
  matched <- ApplyCommonLimits(plots, c("both", "colour", "size"))
  expect_equal(matched$Limits$x, c(1, 100))
  expect_equal(matched$Limits$y, c(-10, 10))
  expect_equal(matched$Limits$color, c(1, 100))
  built <- lapply(matched$Plots, ggplot2::ggplot_build)
  for (axis in c("x.range", "y.range")) {
    expect_equal(built[[1]]$layout$panel_params[[1]][[axis]], built[[2]]$layout$panel_params[[1]][[axis]])
  }
  expect_equal(built[[1]]$data[[1]]$colour[2], built[[2]]$data[[1]]$colour[1])
  expect_equal(built[[1]]$data[[1]]$size[2], built[[2]]$data[[1]]$size[1])
  result <- AssemblePlots(plots, CommonLimits = "y", ReturnMetadata = TRUE,
                          GlobalLayers = list(ggplot2::geom_hline(yintercept = 25)))
  expect_equal(result$CommonLimits$y, c(-10, 25))
  plots[[1]] <- plots[[1]] + ggplot2::coord_cartesian(ylim = c(-2, 2))
  expect_error(ApplyCommonLimits(plots, "y"), "coordinate limits")
  expect_equal(ApplyCommonLimits(plots, "x")$Plots[[1]]$coordinates$limits$y, c(-2, 2))
  plots[[2]] <- ggplot2::ggplot(mtcars, ggplot2::aes(mpg, wt)) + ggplot2::geom_point()
  expect_error(ApplyCommonLimits(plots, "x"), "transformation")
})
