test_that("both distribution plots keep identically labelled variables separate", {
  df_Data <- data.frame(a = 1:8, b = 2:9, c = 3:10)
  attr(df_Data$a, "label") <- attr(df_Data$b, "label") <- "Score"
  vars_Show <- names(df_Data)
  expected <- c("a\nScore", "b\nScore", "c")
  expect_equal(.CreateFacetLabels(df_Data, vars_Show), expected)
  expect_equal(.CreateFacetLabels(df_Data, vars_Show, FALSE), vars_Show)
  expect_equal(.CreateFacetLabels(df_Data, "a", style = "label_only"), "Score")
  expect_equal(.CreateFacetLabels(df_Data, "a", style = "both"), "a\nScore")
  expect_equal(.CreateFacetLabels(df_Data, "a", style = "variable_only"), "a")
  p <- PlotContinuousDistributions(df_Data, vars_Show)
  expect_equal(levels(p$data$name), expected)
  df_Cat <- data.frame(a = factor(c("A", "B")), b = factor(c("C", "D")))
  attr(df_Cat$a, "label") <- attr(df_Cat$b, "label") <- "Score"
  p <- PlotCategoricalDistributions(df_Cat, names(df_Cat))
  expect_equal(levels(p$data$Variable), expected[1:2])
})
