test_that("interactive tiles retain labels, data and static layers", {
  skip_if_not_installed("ggiraph")
  skip_if_not_installed("plotly")
  df_Test <- mtcars
  attr(df_Test$mpg, "label") <- "Fuel & efficiency"
  result <- PlotCorrelationsHeatmap(df_Test, "mpg", c("wt", "hp"))
  p <- result$Unadjusted$plot + ggplot2::labs(title = "Fuel use") + ggplot2::theme_bw()
  before <- ggplot2::ggplot_build(p)$data
  widget <- MakeInteractive(p)
  expect_s3_class(widget, "girafe")
  expect_match(widget$x$html, "Fuel use", fixed = TRUE)
  expect_match(widget$x$html, "Paired observations: 32", fixed = TRUE)
  expect_identical(ggplot2::ggplot_build(p)$data, before)
  direct <- plotly::ggplotly(p, tooltip = "text")
  hover <- unlist(lapply(direct$x$data, function(trace) trace$text))
  expect_true(any(grepl("Pearson correlation", hover)))
  expect_true(any(grepl("Fuel &amp; efficiency", hover, fixed = TRUE)))
})

test_that("points keep custom text and added layers", {
  skip_if_not_installed("plotly")
  df_Points <- data.frame(x = 1:2, y = 3:4, label = c("One", "Two"))
  p <- ggplot2::ggplot(df_Points, ggplot2::aes(x, y, text = label)) +
    ggplot2::geom_point() + ggplot2::geom_hline(yintercept = 3)
  widget <- MakeInteractive(p)
  expect_s3_class(widget, "plotly")
  expect_equal(as.character(widget$x$data[[1]]$text), df_Points$label)
  expect_error(MakeInteractive(list(p)), "single ggplot")
})

test_that("pair fields escape labels and omit missing results", {
  hover <- ScidrPairHover("A < B", "C & D", 0.0001, NA_real_, "Phi", 0.5)
  expect_match(hover, "A &lt; B", fixed = TRUE)
  expect_match(hover, "p: &lt; 0.001", fixed = TRUE)
  expect_false(grepl("FDR|NA|Paired", hover))
})

test_that("swimmer points include visit details before direct conversion", {
  skip_if_not_installed("plotly")
  df_Visits <- data.frame(id = rep(1:2, each = 3), visit = rep(1:3, 2),
                          status = c(0, 1, 1, 1, 0, 0))
  p <- PlotSwimmerTransitions(df_Visits, id, visit, status, return_data = TRUE)$plot
  expect_s3_class(p, "ggplot")
  hover <- unlist(lapply(MakeInteractive(p)$x$data, function(trace) trace$text))
  expect_true(any(grepl("Visit: 2", hover, fixed = TRUE)))
})

test_that("missingness tiles use requested codebook fields only", {
  skip_if_not_installed("ggiraph")
  df_Test <- data.frame(site = c("A&B", NA), marker = c(1, NA), private = 1:2)
  attr(df_Test$site, "label") <- "Study site"
  p <- PlotMissingData(df_Test, variables = "marker", HoverVars = "site", Relabel = TRUE)
  expect_match(p$data$hover_display[1], "Study site: A&amp;B", fixed = TRUE)
  expect_false(any(grepl("private|site: NA", p$data$hover_display)))
  expect_s3_class(MakeInteractive(p), "girafe")
})

test_that("boxed cutoffs remain visible on interactive points", {
  skip_if_not_installed("ggiraph")
  p <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg, text = rownames(mtcars))) +
    ggplot2::geom_point() + ggplot2::geom_hline(yintercept = 20) +
    ggplot2::annotate("label", x = 4, y = 20, label = "Cutoff")
  widget <- MakeInteractive(p)
  expect_s3_class(widget, "girafe")
  expect_match(widget$x$html, "Cutoff", fixed = TRUE)
  expect_match(widget$x$html, "Mazda RX4", fixed = TRUE)
})

test_that("binary hover follows the actual positive level", {
  df_Test <- data.frame(binary = rep(c("yes", "no"), 6), score = 1:12)
  df_Map <- CreateBinaryMapping(df_Test, "binary")
  df_Map$PositiveLevel <- "no"
  result <- PlotPointCorrelationsHeatmap(df_Test, "binary", "score", binary_map = df_Map)
  hover <- result$Unadjusted$plot$data$PlotText
  expect_match(hover, "Level coded 1: no", fixed = TRUE)
  expect_match(hover, "Point-biserial r:", fixed = TRUE)
})

test_that("spider chart shortcut and delayed conversion agree", {
  skip_if_not_installed("plotly")
  df_Test <- iris
  attr(df_Test$Sepal.Length, "label") <- "Sepal length"
  p <- PlotSpiderChart(df_Test, names(iris)[1:4], group_var = "Species", tooltip_digits = 3)
  shortcut <- PlotSpiderChart(df_Test, names(iris)[1:4], group_var = "Species",
                              tooltip_digits = 3, interactive = TRUE)
  built <- plotly::plotly_build(MakeInteractive(p + ggplot2::labs(title = "Profiles")))
  direct <- plotly::plotly_build(shortcut)
  expect_equal(built$x$layout$title$text, "Profiles")
  expect_length(built$x$data, 3)
  expect_equal(built$x$data[[1]]$type, "scatterpolar")
  expect_equal(built$x$data[[1]]$text, direct$x$data[[1]]$text)
  expect_match(built$x$data[[1]]$text[1], "Sepal length", fixed = TRUE)
  expect_match(built$x$data[[1]]$text[1], "Non-missing N: 50", fixed = TRUE)
  expect_s3_class(p, "ggplot")
  converted <- plotly::ggplotly(p, tooltip = "text")
  expect_true(any(grepl("Non-missing N", unlist(lapply(converted$x$data, function(z) z$text)))))
})

test_that("faceted spider widgets retain group panels and hover values", {
  skip_if_not_installed("plotly")
  p <- PlotSpiderChart(iris, names(iris)[1:4], group_var = "Species", Facet = TRUE)
  widget <- MakeInteractive(p)
  expect_true("xaxis3" %in% names(widget$x$layout))
  hover <- unlist(lapply(widget$x$data, function(trace) trace$text))
  expect_true(any(grepl("Non-missing N: 50", hover, fixed = TRUE)))
})
