test_that("signed p-value plots use the selected BH family for points and labels", {
  set.seed(12)
  df_Test <- data.frame(
    group = factor(rep(c("B", "A"), each = 30)),
    x = rnorm(60) + rep(c(0.6, 0), each = 30),
    y = rnorm(60)
  )
  p <- PlotPValueComparisons(df_Test, "group", c("y", "x"), x_axis = "signed_logp",
                             PVar = "PValueFDR", sort_by = "q")
  expect_s3_class(p$ComparisonTable, "gtsummary")
  expect_identical(p$data$Variable, c("x", "y"))
  expect_lt(p$data$p.value[1], 0.05)
  expect_gt(p$data$p.adj[1], 0.05)
  expect_equal(p$data$xvar, -log10(p.adjust(p$data$p.value, "BH")))
  expect_true(all(p$data$Sig == "ns"))
  expect_false(any(p$Results$Significant))
  expect_equal(nrow(ggplot2::ggplot_build(p)$data[[3]]), 0L)
  df_Test$group <- relevel(df_Test$group, "B")
  reversed <- PlotPValueComparisons(df_Test, "group", x_axis = "signed_logp", PVar = "PValueFDR")
  expect_equal(reversed$data$xvar, -p$data$xvar)
})

test_that("effect plots use the comparison table and respect factor order", {
  skip_if_not_installed("effectsize")
  df_Test <- data.frame(group = rep(c("A", "B"), each = 20),
                        up = c(1:20, 5:24), down = c(21:40, 1:20))
  p <- PlotPValueComparisons(df_Test, "group", x_axis = "signed_effect", sort_by = "effect")
  expect_identical(p$data$Variable, c("down", "up"))
  expect_equal(p$data$xvar, c(-20, 4) / sd(1:20))
  expect_equal(abs(p$data$xvar), p$data$effect_size)
  df_Test$group <- rep(LETTERS[1:4], each = 10)
  multi <- PlotPValueComparisons(df_Test, "group", "up", x_axis = "effect")
  expect_equal(multi$data$ES_Method, "Cohen's f")
  expect_equal(multi$data$xvar, multi$ComparisonTable$table_body$effect_size[1])
  expect_error(PlotPValueComparisons(df_Test, "group", "up", x_axis = "signed_logp"), "two observed")
})

test_that("filtering preserves categories and removes excluded outcomes before adjustment", {
  df_Test <- data.frame(g = rep(c("A", "B"), each = 20), x = 1:40,
                        category = factor(rep(1:4, 10)), GroupVariablex = 40:1)
  df_Test$x[1:12] <- NA
  expect_warning(p <- PlotPValueComparisons(df_Test, "g", max_levels = 3,
    max_missing = 0.25, VariableCategories = c("a", "b", "c")), "Excluded")
  expect_equal(p$data$Variable, "GroupVariablex")
  expect_equal(p$data$Category, "c")
  expect_equal(p$data$p.adj, p$data$p.value)
  expect_setequal(p$Results$Outcome[p$Results$Status == "failed"], c("x", "category"))
  expect_error(PlotPValueComparisons(df_Test, "g", "category", x_axis = "signed_effect"), "continuous")
  expect_error(PlotPValueComparisons(df_Test, "g", max_levels = 1), "max_levels")
  expect_error(PlotPValueComparisons(df_Test, "g", max_missing = 2), "max_missing")
})
