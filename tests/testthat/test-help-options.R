test_that("templates create parent folders and protect existing files", {
  for (copy_template in list(use_GetStartedScript, use_EDATemplate)) {
    fn_Output <- file.path(tempfile(), "template")
    expect_identical(suppressMessages(copy_template(fn_Output)), fn_Output)
    content <- readLines(fn_Output, warn = FALSE)
    expect_gt(length(content), 1)
    expect_error(copy_template(fn_Output), "already exists")
    expect_identical(readLines(fn_Output, warn = FALSE), content)
  }
})

test_that("split violins display group counts and labels", {
  df_Test <- iris[1:95, ]
  df_Test$Species <- droplevels(df_Test$Species)
  attr(df_Test$Sepal.Length, "label") <- "Sepal length (cm)"
  p <- PlotSplitViolin(df_Test, Sepal.Length, Species, n_position = "top",
    n_size = 4, use_var_label_as_title = TRUE, left_group = "versicolor")
  expect_identical(p$labels$title, "Sepal length (cm)")
  expect_identical(p$labels$y, "Sepal length (cm)")
  counts <- tail(ggplot2::ggplot_build(p)$data, 1)[[1]]
  expect_identical(counts$label, c("n=45", "n=50"))
  expect_true(all(counts$size == 4))
})

test_that("swimmer plots use the state label and spider charts use widget dimensions", {
  df_Visits <- data.frame(ID = rep(1:4, each = 3), Visit = rep(1:3, 4),
    Status = factor(rep(c("A", "B"), 6)))
  codebook <- data.frame(Variable = "Status", Label = "Treatment status")
  p <- PlotTimeSwimmer(df_Visits, id_var = "ID", time_var = "Visit", State = "Status",
    codebook = codebook)
  expect_identical(p$labels$colour, "Treatment status")
  skip_if_not_installed("plotly")
  widget <- PlotSpiderChart(iris, names(iris)[1:4], group_var = "Species",
    interactive = TRUE, InteractiveWidth = 530, InteractiveHeight = 410)
  expect_equal(widget$width, 530)
  expect_equal(widget$height, 410)
})

test_that("legacy label cutoffs agree with the common threshold", {
  df_Test <- droplevels(iris[1:100, ])
  Fit <- function(...) Plot2GroupStats(df_Test, names(iris)[1:3],
    impClust = "versicolor", normalClust = "setosa", group_var = "Species", ...)
  expect_warning(old <- Fit(label_q = .02), "deprecated")
  current <- Fit(Pthresh = .02)
  expect_equal(old$Results, current$Results)
  expect_error(Fit(Pthresh = .01, label_q = .02), "only one")
})
