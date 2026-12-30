test_that("directional hovers preserve displayed cells and both probabilities", {
  skip_if_not_installed("ggiraph")
  skip_if_not_installed("htmlwidgets")
  set.seed(28)
  df_Test <- data.frame(a = rnorm(80), b = rnorm(80),
                        c = factor(rep(0:1, 40)), d = factor(sample(0:1, 80, TRUE)))
  for (triangle in c("full", "upper", "lower")) {
    obj <- PlotDirectionalHeatmaps(df_Test, variables = names(df_Test), triangle = triangle)
    for (view in c("Unadjusted", "FDRCorrected")) {
      p <- obj[[view]]$plot
      df_Shown <- tail(p$layers, 1)[[1]]$data
      df_Pairs <- df_Shown[df_Shown$XVar != df_Shown$YVar, ]
      expect_equal(nrow(df_Pairs), if (triangle == "full") 12L else 6L)
      expect_setequal(unique(df_Pairs$test), c("pearson", "Phi", "Point Correlation"))
      pearson <- df_Pairs$test == "pearson"
      expected <- FormatPlotTooltip(
        Row = df_Pairs$YLabel, Column = df_Pairs$XLabel, Test = df_Pairs$test,
        Correlation = df_Pairs$correlation, Pairs = df_Pairs$nPairs,
        p = ifelse(pearson, df_Pairs$P, df_Pairs$p_value),
        FDR = ifelse(pearson, df_Pairs$P_adj, df_Pairs$p.adj)
      )
      expect_identical(df_Pairs$HoverText, expected)
      widget <- MakeInteractive(p, if (view == "Unadjusted") "auto" else "girafe")
      expect_s3_class(widget, "girafe")
      expect_equal(lengths(regmatches(widget$x$html, gregexpr(" title=", widget$x$html))),
                   nrow(df_Shown))
      expect_error(MakeInteractive(p, "plotly"), "drops directional heatmap tiles")
    }
  }
})
