test_that("contrast text is centered in the corresponding categorical segment", {
  df_Test <- data.frame(
    Diagnosis = rep(c("Control", "Impaired"), c(73, 27)),
    Site = rep(c("East", "West", NA_character_), c(55, 33, 12))
  )
  for (mode in c("percent", "count")) {
    p <- PlotCategoricalDistributions(df_Test, variables = names(df_Test), LabelType = mode)
    built <- ggplot2::ggplot_build(p)$data
    df_Bars <- built[[1]]
    df_Text <- built[[2]]
    expect_gt(length(unique(df_Text$colour)), 1)
    expect_identical(df_Text$group, df_Bars$group)
    expect_equal(df_Text$y, (df_Bars$ymin + df_Bars$ymax) / 2)
    control <- startsWith(df_Text$label, "Control")
    expect_equal(df_Text$y[control], if (mode == "count") 36.5 else .365)
  }
})
