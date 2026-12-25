test_that("the PCA lollipop plot preserves all scores, labels and marker groups", {
  df_Panel <- iris[1:4]
  attr(df_Panel$Sepal.Length, "label") <- "Sepal length"
  df_Panel$RC1 <- 0
  vars_Panel <- names(df_Panel)[1:4]
  groups <- rep(c("Sepal", "Petal"), each = 2)
  fit <- PCA_CreateObject(df_Panel, variables = vars_Panel, rotate = "varimax",
                          VariableCategories = groups, n_components = 3)
  df_Cells <- fit$Lollipop$data
  expect_equal(nrow(df_Cells), 12L)
  expect_identical(levels(df_Cells$name), fit$ScoreNames)
  expect_identical(df_Cells$Category, groups[match(df_Cells$Variable, vars_Panel)])
  expect_true("Sepal length" %in% df_Cells$Labels)
  expect_true(all(table(df_Cells$Variable, df_Cells$name) == 1L))
  for (variable in vars_Panel) {
    df_Row <- df_Cells[df_Cells$Variable == variable, ]
    observed <- cor(df_Panel[[variable]], fit$CombinedData[as.character(df_Row$name)])
    expect_equal(df_Row$value, as.numeric(observed), tolerance = 1e-7)
  }
  layers <- ggplot2::ggplot_build(fit$Lollipop)$data
  expect_equal(nrow(layers[[1]]), 12L)
  expect_equal(nrow(layers[[2]]), 12L)
  expect_equal(layers[[1]]$yend, layers[[2]]$y)
  expect_true(all(layers[[1]]$y == 0))
  expect_length(unique(layers[[2]]$colour), 2L)
  expect_false(anyNA(layers[[2]]$colour))
  plain <- PCA_CreateObject(df_Panel, variables = vars_Panel, rotate = "none")
  expect_identical(unique(ggplot2::ggplot_build(plain$Lollipop)$data[[2]]$colour), "black")
})
