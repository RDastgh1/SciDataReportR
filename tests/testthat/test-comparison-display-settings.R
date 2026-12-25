test_that("two by two tests share correction settings and effect magnitude", {
  df_Test <- data.frame(g = factor(rep(c("A", "B"), each = 10)),
    f = factor(rep(c("No", "Yes", "No", "Yes"), c(8, 2, 2, 8))))
  for (correct in c(FALSE, TRUE)) {
    expected <- stats::chisq.test(table(df_Test$g, df_Test$f), correct = correct)$p.value
    table <- MakeComparisonTable(df_Test, "g", "f", continuity_correction = correct)
    matrix <- PlotPairwiseMiningMatrix(df_Test, "g", "f", "A", continuity_correction = correct)
    chi <- PlotChiSqCovar(df_Test, "g", "f", continuity_correction = correct)
    for (object in list(table, matrix, chi)) {
      expect_equal(object$Results$PValue, expected)
      expect_identical(object$Metadata$Arguments$continuity_correction, correct)
      expect_equal(object$Metadata$Adjustment$NTests, 1)
    }
    expect_equal(table$Results$effect_size, 0.6)
    expect_equal(matrix$Results$CramersV, 0.6)
    expect_equal(chi$p$data$cramers_v, 0.6)
  }
})

test_that("both comparison plots use the selected p-values and original family", {
  df_Test <- droplevels(iris[1:100, ])
  table <- MakeComparisonTable(df_Test, "Species", names(iris)[1:4])
  for (column in c("PValue", "PValueFDR")) {
    two <- Plot2GroupStats(table, variables = names(iris)[1:2], PVar = column, x_axis = "logp", sort_by = "none")
    p <- PlotPValueComparisons(table, variables = names(iris)[1:2], PVar = column)
    expect_equal(two$pvaltable$xvar, p$data$xvar)
    expect_equal(two$pvaltable$xvar, -log10(two$Results[[column]]))
    expect_equal(two$Metadata$Adjustment$NTests, 4)
    expect_equal(p$Metadata$Adjustment$NTests, 4)
  }
  expect_error(Plot2GroupStats(table, continuity_correction = TRUE), "raw data")
})
