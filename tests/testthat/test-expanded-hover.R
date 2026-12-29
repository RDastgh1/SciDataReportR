test_that("tooltip fields are escaped and missing results are omitted", {
  expect_equal(FormatPlotTooltip(Feature = c("A&B", NA), p = c(1e-6, 0.01), FDR = NA_real_),
    c("<b>Feature: A&amp;B</b><br>p: &lt; 0.001", "<b>p: 0.010</b>"))
  expect_error(FormatPlotTooltip(A = 1:2, B = 1:3), "scalar")
})

test_that("hover text does not split participant trajectories", {
  df_Data <- data.frame(ID = rep(letters[1:2], each = 3), Visit = rep(1:3, 2), Pulse = 61:66)
  p <- PlotFeatureTrajectories(df_Data, "Pulse", "ID", "Visit")
  layers <- ggplot2::ggplot_build(p)$data
  expect_equal(length(unique(layers[[1]]$group)), 2)
  expect_true(any(grepl("Pulse", layers[[1]]$text)))
  skip_if_not_installed("plotly")
  widget <- MakeInteractive(p)
  expect_s3_class(widget, "plotly")
  expect_identical(MakeInteractive(widget), widget)
})

test_that("assembled plots retain their source hover fields", {
  skip_if_not_installed("plotly")
  p <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg, text = rownames(mtcars))) +
    ggplot2::geom_point()
  grid <- AssemblePlots(list(p, p), ncol = 2, CollectLegend = FALSE, Theme = NULL)
  widget <- plotly::plotly_build(MakeInteractive(grid))
  expect_equal(length(widget$x$data), 2)
  expect_true(all(vapply(widget$x$data, function(trace) "Mazda RX4" %in% trace$text, logical(1))))
})

test_that("raincloud points retain values without splitting distributions", {
  skip_if_not_installed("ggrain")
  p <- PlotContinuousDistributions(mtcars, "mpg")
  layers <- ggplot2::ggplot_build(p)$data
  expect_true(any(vapply(layers, function(df_Layer) {
    nrow(df_Layer) == nrow(mtcars) && any(grepl("Mean:", df_Layer$text))
  }, logical(1))))
  skip_if_not_installed("ggiraph")
  expect_s3_class(MakeInteractive(p), "girafe")
})

test_that("cluster flows carry original path frequencies into Plotly", {
  skip_if_not_installed("ggalluvial")
  skip_if_not_installed("plotly")
  df_Data <- data.frame(k2 = c(1, 1, 2, 2), k3 = c(1, 1, 2, 3))
  p <- Cluster_PlotSplits(df_Data)$plot
  trace <- plotly::plotly_build(MakeInteractive(p))$x$data[[1]]
  expect_equal(trace$type, "parcats")
  expect_equal(sum(trace$counts), nrow(df_Data))
})

test_that("group comparisons retain individual hover values within repeated labels", {
  skip_if_not_installed("plotly")
  df_Test <- data.frame(g = rep(c("A", "B"), each = 5), x = 1:10, y = 101:110)
  df_Book <- data.frame(Variable = c("x", "y"), Label = "Concentration")
  expect_warning(p <- PlotFeatureGroupComparisons(df_Test, c("x", "y"), "g", df_Book), "x, y")
  traces <- plotly::plotly_build(MakeInteractive(p))$x$data
  tips <- unlist(lapply(traces, function(trace) {
    if (identical(trace$mode, "markers")) trace$text
  }), use.names = FALSE)
  expected <- FormatPlotTooltip(Feature = "Concentration", Group = rep(df_Test$g, 2),
                                Value = c(df_Test$x, df_Test$y))
  expect_equal(sort(tips), sort(expected))
})
