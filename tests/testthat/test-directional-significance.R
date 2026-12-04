test_that("binary directional heatmaps render with the Phi significance symbols", {
  df_Test <- data.frame(
    binary_a = factor(rep(c("no", "yes"), each = 40)),
    binary_b = factor(rep(c("no", "yes"), each = 40)),
    continuous = seq_len(80)
  )
  vars_Binary <- c("binary_a", "binary_b")

  for (include_trend in c(FALSE, TRUE)) {
    expected <- PlotPhiHeatmap(df_Test, vars_Binary,
      IncludeTrendSymbol = include_trend)
    df_Expected <- expected$Unadjusted$PvalTable

    for (vars_Selected in list(vars_Binary, names(df_Test))) {
      result <- PlotDirectionalHeatmaps(df_Test, variables = vars_Selected,
        IncludeTrendSymbol = include_trend)
      df_Phi <- result$Unadjusted$data
      df_Phi <- df_Phi[df_Phi$test == "Phi", ]
      expect_identical(df_Phi$XVar, df_Expected$XVar)
      expect_identical(df_Phi$YVar, df_Expected$YVar)
      expect_identical(df_Phi$stars, df_Expected$`p<.05`)
      expect_identical(df_Phi$stars_FDR, df_Expected$p.adj.signif)
      expect_true(any(nzchar(df_Phi$stars)))

      for (variant in c("Unadjusted", "FDRCorrected")) {
        built <- NULL
        expect_no_error(built <- ggplot2::ggplot_build(result[[variant]]$plot))
        df_Text <- built$data[[length(built$data)]]
        df_Plot <- result[[variant]]$plot$layers[[length(built$data)]]$data
        phi_tiles <- df_Plot$test == "Phi"
        symbols <- if (variant == "Unadjusted") df_Phi$stars else df_Phi$stars_FDR
        expect_identical(df_Text$label[phi_tiles], symbols)
      }
    }
  }
})
