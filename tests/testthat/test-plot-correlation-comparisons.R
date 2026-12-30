test_that("PlotCorrelationComparisons returns labelled, FDR-corrected static results", {
  set.seed(42)
  df_Test <- data.frame(
    Group = factor(rep(c("Reference", "Comparison"), each = 50),
      levels = c("Reference", "Comparison")),
    x = rnorm(100),
    y = rnorm(100),
    z = rnorm(100)
  )
  df_Test$y[51:100] <- df_Test$x[51:100] + rnorm(50, sd = 0.2)
  df_Test$x <- sjlabelled::set_label(df_Test$x, "Exposure")
  df_Test$y <- sjlabelled::set_label(df_Test$y, "Outcome")

  out <- PlotCorrelationComparisons(
    data = df_Test,
    predictor_vars = c("x", "z"),
    outcome_vars = "y",
    group_var = "Group"
  )

  expect_s3_class(out$Unadjusted$plot, "ggplot")
  expect_s3_class(out$FDRCorrected$plot, "ggplot")
  expect_identical(out$Metadata$ReferenceGroup, "Reference")
  expect_identical(out$Metadata$ComparisonGroup, "Comparison")
  expect_true(all(c("PAdjusted", "InferenceStatus", "CellId") %in% names(out$Results)))
  expect_true(all(out$Results$PredictorLabel %in% c("Exposure", "z")))
  expect_match(out$Metadata$InferenceStatus, "Pearson")
  expect_equal(
    out$Unadjusted$delta_r,
    out$Unadjusted$r_comparison - out$Unadjusted$r_reference
  )
  expect_equal(
    out$FDRCorrected$p,
    ApplyFDRCorrection(out$Unadjusted$p, fdr_scope = "matrix", symmetric = FALSE)
  )
  expect_equal(out$p, out$Unadjusted)
  expect_equal(out$p_fdr, out$FDRCorrected)
})

test_that("PlotCorrelationComparisons reports approximation status", {
  set.seed(1)
  df_Test <- data.frame(
    Group = rep(c("A", "B"), each = 20),
    x = rnorm(40),
    y = rnorm(40),
    age = rnorm(40)
  )

  out_spearman <- PlotCorrelationComparisons(
    df_Test,
    predictor_vars = "x",
    outcome_vars = "y",
    group_var = "Group",
    method = "spearman"
  )
  out_partial <- PlotCorrelationComparisons(
    df_Test,
    predictor_vars = "x",
    outcome_vars = "y",
    group_var = "Group",
    covariates = "age"
  )

  expect_match(out_spearman$Results$InferenceStatus, "Approximate.*Spearman")
  expect_match(out_partial$Results$InferenceStatus, "Approximate.*partial")
})

test_that("PlotCorrelationComparisons validates group selection", {
  df_Test <- data.frame(
    Group = rep(c("A", "B", "C"), each = 5),
    x = seq_len(15),
    y = rev(seq_len(15))
  )

  expect_error(
    PlotCorrelationComparisons(df_Test, "x", "y", "Group"),
    "Specify `comparison_group` and `reference_group`"
  )
  expect_error(
    PlotCorrelationComparisons(
      df_Test, "x", "y", "Group",
      comparison_group = "A", reference_group = "Missing"
    ),
    "was not found"
  )

  expect_error(
    PlotCorrelationComparisons(
      df_Test[seq_len(7), ], "x", "y", "Group",
      comparison_group = "A", reference_group = "B"
    ),
    "contains only"
  )
})

test_that("PlotCorrelationComparisons provides Plotly and ggiraph widgets", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("ggiraph")

  set.seed(5)
  df_Test <- data.frame(
    Group = rep(c("A", "B"), each = 20),
    x = rnorm(40),
    y = rnorm(40)
  )

  out <- PlotCorrelationComparisons(
    df_Test,
    predictor_vars = "x",
    outcome_vars = "y",
    group_var = "Group",
    interactive = "both"
  )

  expect_s3_class(out$Interactive$Plotly$FDRCorrected, "plotly")
  expect_s3_class(out$Interactive$Girafe$FDRCorrected, "girafe")
  expect_no_error(plotly::plotly_build(out$Interactive$Plotly$FDRCorrected))
})
test_that("comparison plots distinguish zero, self-comparisons and signed differences", {
  df_Test <- data.frame(group = factor(mtcars$am), mtcars)
  vars_Test <- c("wt", "mpg", "hp")
  out <- PlotCorrelationComparisons(df_Test, vars_Test, group_var = "group")
  expect_identical(out$Metadata$ReversalStyle, "none")
  expect_equal(out$Metadata$ColorLimits, c(-0.6, 0.6))
  for (plot in list(out$Unadjusted$plot, out$FDRCorrected$plot)) {
    built <- ggplot2::ggplot_build(plot)
    fill <- built$plot$scales$get_scales("fill")
    expect_equal(fill$map(seq(-0.6, 0.6, by = 0.3)),
                 c("#FF9500", "#B74905", "#101014", "#007996", "#00DFFF"))
    expect_true(all(built$data[[1]]$colour == "#45454B"))
    df_Diagonal <- built$data[[2]]
    expect_true(all(df_Diagonal$fill == "#35353B"))
    expect_equal(as.numeric(df_Diagonal$x + df_Diagonal$y), rep(4, 3))
  }

  custom <- PlotCorrelationComparisons(
    df_Test, vars_Test, group_var = "group", low_color = "red",
    mid_color = "white", high_color = "blue", color_limits = c(-1, 2)
  )
  fill <- custom$Unadjusted$plot$scales$get_scales("fill")
  expect_equal(fill$map(c(-1, 0, 2)), c("#FF0000", "#FFFFFF", "#0000FF"))
  expect_equal(custom$Unadjusted$delta_r, out$Unadjusted$delta_r)
})

test_that("large reversals expand the scale and keep white stars on both plots", {
  set.seed(92)
  df_Test <- data.frame(group = rep(c("A", "B"), each = 30), x = rnorm(60))
  df_Test$y <- df_Test$x * rep(c(-1, 1), each = 30) + rnorm(60, sd = 0.2)
  out <- PlotCorrelationComparisons(df_Test, "x", "y", "group")
  limit <- abs(out$Results$DeltaR)
  expect_gt(limit, 0.6)
  expect_equal(out$Metadata$ColorLimits, c(-limit, limit))
  for (plot in list(out$Unadjusted$plot, out$FDRCorrected$plot)) {
    layers <- ggplot2::ggplot_build(plot)$data
    expect_identical(layers[[length(layers)]]$colour, "white")
    expect_identical(layers[[length(layers)]]$label, "***")
  }
  expect_length(add_delta_r_and_stars(out)$layers, 3)
  outlined <- PlotCorrelationComparisons(df_Test, "x", "y", "group", reversal_style = "outline")
  expect_identical(ggplot2::ggplot_build(outlined$Unadjusted$plot)$data[[2]]$colour, "white")
})
