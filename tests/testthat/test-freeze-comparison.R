test_that("a comparison table keeps its visible labels, effects and footnotes", {
  skip_if_not_installed("kableExtra")
  df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
  comparison <- MakeComparisonTable(df_All, group_var = "Diagnosis",
    variables = c("Ab_42", "tau"), covariates = "age", AddEffectSize = TRUE)
  page <- FreezeTableHeader(comparison)
  box <- FreezeTableHeader(comparison, height = "400px", width = "100%",
                           header_background = "#EEEEDD")
  for (output in list(page, box)) {
    expect_s3_class(output, "kableExtra")
    expect_match(as.character(output), "position: *sticky")
    for (value in c("Amyloid beta 42", "Control", "Impaired", "Effect size", "HC3")) {
      expect_match(as.character(output), value, fixed = TRUE)
    }
  }
  expect_match(as.character(page), "data-sdr-sticky")
  expect_match(as.character(box), "400px")
  expect_match(as.character(box), "#EEEEDD")
  expect_false(grepl("data-sdr-sticky", as.character(box)))
})
