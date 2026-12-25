test_that("association plots retain ggstatsplot results and codebook labels", {
  df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
  colors <- SciDataPalette(2, names = FALSE)
  scatter <- PlotAssociations(df_All, "age", "AXL")
  expected <- stats::cor.test(df_All$age, df_All$AXL)
  expect_equal(scatter$Results$PValue, expected$p.value)
  expect_equal(scatter$Results$N, sum(complete.cases(df_All[c("age", "AXL")])))
  expect_equal(scatter$labels$x, attr(df_All$age, "label"))
  expect_equal(scatter$labels$y, attr(df_All$AXL, "label"))
  layers <- ggplot2::ggplot_build(scatter)$data
  expect_equal(unique(layers[[1]]$colour), colors[1])
  expect_equal(unique(layers[[2]]$colour), colors[2])

  bars <- PlotAssociations(df_All, "Diagnosis", "Genotype")
  df_Counts <- table(df_All$Diagnosis, df_All$Genotype)
  expected <- withr::with_seed(1, stats::fisher.test(df_Counts, simulate.p.value = TRUE, B = 10000))
  expect_identical(bars$Results$Test, "Fisher (sim.)")
  expect_match(bars$labels$subtitle, "Fisher")
  expect_lt(bars$Results$MinExpected, 5)
  forced <- PlotAssociations(df_All, "Diagnosis", "Genotype", CatMethod = "chisq", ShowBarTests = TRUE)
  expect_equal(forced$Results$PValue, suppressWarnings(stats::chisq.test(df_Counts)$p.value))
  expect_equal(bars$Results$PValue, expected$p.value)
  fills <- ggplot2::ggplot_build(bars)$plot$scales$get_scales("fill")
  expect_setequal(fills$get_labels(), levels(df_All$Diagnosis))
  expect_equal(unname(fills$map(levels(df_All$Diagnosis))), colors)

  groups <- PlotAssociations(df_All, "AXL", "Diagnosis")
  expect_equal(groups$labels$y, attr(df_All$AXL, "label"))
  expect_equal(groups$Results$PValue, stats::t.test(AXL ~ Diagnosis, data = df_All)$p.value)
  expect_equal(groups$Results$PValue, PlotAssociations(df_All, "Diagnosis", "AXL")$Results$PValue)
  expect_equal(groups$Results$PValue, ggstatsplot::extract_stats(groups)$subtitle_data$p.value)

  multiple <- PlotAssociations(df_All, "Genotype", "AXL")
  expect_equal(multiple$Results$PValue, stats::oneway.test(AXL ~ Genotype, data = df_All)$p.value)
})

test_that("categorical associations keep observed missing values", {
  df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
  df_All$Diagnosis[1:10] <- NA
  bars <- PlotAssociations(df_All, "Diagnosis", "sex")
  expect_equal(bars$Results$N, nrow(df_All))
  expect_equal(bars$labels$x, attr(df_All$sex, "label"))
  df_Counts <- table(df_All$Diagnosis, df_All$sex, useNA = "ifany")
  expected <- withr::with_seed(1, stats::fisher.test(df_Counts, simulate.p.value = TRUE, B = 10000))
  expect_equal(bars$Results$MinExpected, min(suppressWarnings(stats::chisq.test(df_Counts))$expected))
  expect_equal(bars$Results$PValue, expected$p.value)
})
