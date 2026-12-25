test_that("composition heatmaps replace binary prevalence and retain denominators", {
  df <- data.frame(
    Cluster = factor(rep(c("2", "1"), each = 4), levels = c("2", "1")),
    high_bp = c("Yes", "Yes", "No", NA, "No", "No", "No", "Yes"),
    anemia = c(TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE),
    ckd = c(1, 0, 0, 0, 1, 1, 1, 0)
  )
  attr(df$high_bp, "label") <- "Systolic BP >= 130 mmHg"

  plot <- Cluster_PlotComposition(df, c("high_bp", "anemia", "ckd"), df$Cluster, style = "heatmap")
  summary <- attr(plot, "prevalence")

  expect_s3_class(plot, "ggplot")
  expect_identical(levels(summary$Cluster), c("All", "2", "1"))
  bp_b <- summary[summary$Variable == "high_bp" & summary$Cluster == "2" & summary$Value == "Yes", ]
  expect_equal(bp_b$Prevalence, 2 / 3)
  expect_equal(bp_b$N, 3)
  expect_equal(summary$Prevalence[summary$Variable == "ckd" & summary$Cluster == "All" & summary$Value == "1"], 0.5)
  expect_true("Systolic BP >= 130 mmHg" %in% as.character(summary$Label))
  expect_no_error(ggplot2::ggplot_build(plot))

  no_cohort <- attr(Cluster_PlotComposition(df, "anemia", df$Cluster, style = "heatmap", show_cohort = FALSE), "prevalence")
  expect_false("All" %in% no_cohort$Cluster)
  selected <- attr(Cluster_PlotComposition(df, c("high_bp", "anemia", "ckd"),
    df$Cluster, style = "heatmap", positive = "Yes"), "prevalence")
  expect_identical(unique(selected$Value), c("Yes", "TRUE", "1"))
  expect_equal(selected$Prevalence[selected$Variable == "anemia" & selected$Cluster == "All"], 3 / 8)
  expect_true(all(vapply(selected[c("N", "PresentN")], is.integer, logical(1))))
  expect_error(Cluster_PlotComposition(df, "missing_var", df$Cluster, style = "heatmap"), "not found")
})
