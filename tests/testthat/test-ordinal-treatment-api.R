test_that("comparison results include both ordinal tests and omit excluded outcomes", {
  df_Test <- data.frame(
    group = factor(rep(c("A", "B"), each = 30)),
    severity = ordered(c(rep(1:3, c(15, 10, 5)), rep(1:3, c(5, 10, 15)))),
    marker = seq_len(60)
  )
  both <- MakeComparisonTable(df_Test, "group", "severity", TreatOrdinalAs = "Both")
  categorical <- MakeComparisonTable(df_Test, "group", "severity", TreatOrdinalAs = "Categorical")
  continuous <- MakeComparisonTable(df_Test, "group", "severity", TreatOrdinalAs = "Continuous")
  expect_equal(both$Results$Status, c("ok", "ok"))
  expect_equal(both$Results$PValue, c(categorical$Results$PValue, continuous$Results$PValue))
  expect_equal(both$Results$PValueFDR, stats::p.adjust(both$Results$PValue, "BH"))
  expect_equal(both$Results$N, c(60, 60))
  excluded <- MakeComparisonTable(df_Test, "group", c("severity", "marker"), TreatOrdinalAs = "Exclude")
  expect_equal(excluded$Results$Outcome, "marker")
})

test_that("PlotZScore uses TreatOrdinalAs and retains Ordinal support", {
  df_Test <- data.frame(
    group = factor(rep(c("Control", "Disease"), each = 6)),
    severity = ordered(rep(c("None", "Mild", "Moderate"), 4),
                       levels = c("None", "Mild", "Moderate")),
    marker = seq_len(12)
  )

  continuous <- PlotZScore(
    df_Test, TargetVar = "group", variables = c("severity", "marker"),
    TreatOrdinalAs = "Continuous"
  )
  excluded <- PlotZScore(
    df_Test, TargetVar = "group", variables = c("severity", "marker"),
    TreatOrdinalAs = "Exclude"
  )

  expect_s3_class(continuous, "ggplot")
  expect_s3_class(excluded, "ggplot")
  expect_equal(excluded$Results$Outcome, "marker")
  expect_true(all(excluded$Results$Status == "ok"))
  empty <- PlotZScore(df_Test, "group", "severity", TreatOrdinalAs = "Exclude")
  expect_equal(nrow(empty$Results), 0L)
  expect_error(
    PlotZScore(df_Test, TargetVar = "group", variables = "severity", TreatOrdinalAs = "Categorical"),
    "requires TreatOrdinalAs"
  )
  expect_no_warning(
    PlotZScore(df_Test, TargetVar = "group", variables = "severity", Ordinal = TRUE)
  )
})

test_that("PlotInteractionEffectsMatrix uses model-safe ordinal treatments", {
  set.seed(1)
  df_Test <- data.frame(
    group = factor(rep(c("Control", "Disease"), each = 12)),
    outcome = stats::rnorm(24),
    severity = ordered(rep(c("None", "Mild", "Moderate"), 8),
                       levels = c("None", "Mild", "Moderate")),
    marker = stats::rnorm(24)
  )

  continuous <- PlotInteractionEffectsMatrix(
    df_Test, interVar = "group", outcome_vars = "outcome",
    predictor_vars = c("severity", "marker"), TreatOrdinalAs = "Continuous"
  )
  categorical <- PlotInteractionEffectsMatrix(
    df_Test, interVar = "group", outcome_vars = "outcome",
    predictor_vars = c("severity", "marker"), TreatOrdinalAs = "Categorical"
  )
  excluded <- PlotInteractionEffectsMatrix(
    df_Test, interVar = "group", outcome_vars = "outcome",
    predictor_vars = c("severity", "marker"), TreatOrdinalAs = "Exclude"
  )

  expect_true(is.list(continuous))
  expect_true(is.list(categorical))
  expect_true(is.list(excluded))
  expect_identical(continuous$Metadata$InteractionMode, "slopes")
  expect_identical(categorical$Metadata$InteractionMode, "coefficients")
  expect_identical(excluded$Metadata$InteractionMode, "slopes")
  expect_false("severity" %in% excluded$Results$Predictor)
  expect_error(
    PlotInteractionEffectsMatrix(
      df_Test, interVar = "group", outcome_vars = "outcome",
      predictor_vars = "marker", TreatOrdinalAs = "Both"
    ),
    "not meaningful"
  )
  expect_error(
    PlotInteractionEffectsMatrix(
      df_Test, interVar = "group", outcome_vars = "severity",
      predictor_vars = "marker", TreatOrdinalAs = "Categorical"
    ),
    "Categorical ordinal outcomes"
  )
  expect_no_warning(
    PlotInteractionEffectsMatrix(
      df_Test, interVar = "group", outcome_vars = "outcome",
      predictor_vars = "marker", Ordinal = TRUE
    )
  )
})
