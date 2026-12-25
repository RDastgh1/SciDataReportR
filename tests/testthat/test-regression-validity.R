test_that("invalid model estimates cannot reappear during extraction", {
  set.seed(71)
  df_Test <- data.frame(x = rep(0:1, each = 50), z = rnorm(100), y = rnorm(100))
  df_Test$b <- factor(df_Test$x)
  df_Test$q <- factor(c(rep(0, 50), rep(0:1, 25)))
  df_Test$dup <- df_Test$x
  CheckFailed <- function(obj) {
    expect_gt(nrow(obj$Results), 0)
    expect_true(all(obj$Results$Status == "failed"))
    expect_true(all(is.na(obj$Results$Estimate)))
    expect_true(all(is.na(obj$Results$PValue)))
    expect_false(any(obj$Results$Significant))
    expect_true(all(!is.na(obj$Results$Reason)))
  }
  for (outcome in c("b", "q")) {
    uni <- suppressWarnings(MakeUnivariateRegressionTable(df_Test, outcome, "x"))
    CheckFailed(uni)
    multi <- suppressWarnings(MultivariableRegressionTable(df_Test, outcome, c("x","z")))
    CheckFailed(multi)
    expect_true(all(is.na(multi$LargeTable$PValue)))
    expect_true(is.na(multi$ModelSummary$ModelPValue))
  }
  CheckFailed(suppressWarnings(MakeUnivariateRegressionTable(df_Test,"y","x","dup")))
  CheckFailed(suppressWarnings(PlotBetaProfile(df_Test,"x","y","dup")))
  CheckFailed(suppressWarnings(MultivariableRegressionTable(df_Test,"y",c("x","dup"))))
  expect_warning(MakeUnivariateRegressionTable(df_Test,"x","z"), "Numeric 0/1")
  expect_warning(MultivariableRegressionTable(df_Test,"x","z"), "Numeric 0/1")
})

test_that("Cox accepts observed failures throughout and rejects monotone likelihood", {
  skip_if_not_installed("survival")
  set.seed(72)
  df_Test <- data.frame(time = rexp(100), event = 1, x = rnorm(100))
  obj <- Survival_Analyze(df_Test, "time", "event", "x")
  fit <- survival::coxph(survival::Surv(time,event) ~ x, data = df_Test)
  expect_equal(obj$Results$Estimate, unname(exp(coef(fit))))
  df_Test$event <- as.integer(df_Test$x > 0)
  df_Test$exposure <- df_Test$event
  bad <- suppressWarnings(Survival_Analyze(df_Test, "time", "event", "exposure"))
  expect_equal(bad$Results$Status, "failed")
  expect_match(bad$Results$Reason, "infinite|converg")
  expect_true(is.na(bad$Results$PValue))
})

test_that("beta adjustments retain BH and selected values and regression defaults use complete cases", {
  set.seed(73)
  df_Test <- data.frame(y = rnorm(100), x = rnorm(100), z = rnorm(100))
  df_Test$z[1:20] <- NA
  res <- MultivariableRegressionTable(df_Test,"y",c("x","z"))
  expect_equal(res$Results$N, c(80,80))
  expect_equal(res$ModelSummary$ImputedPredictorCount, 0)
  for (method in c("bonferroni","holm","none","BH")) {
    profile <- PlotBetaProfile(df_Test, c("x","z"),"y",adjust_method = method, PVar = "AdjustedPValue")
    df_R <- profile$Results
    expect_equal(df_R$AdjustedPValue, p.adjust(df_R$PValue, method))
    expect_equal(df_R$PValueFDR, p.adjust(df_R$PValue, "BH"))
    expect_equal(profile$ResultsTable$FDR, df_R$PValueFDR)
    expect_equal(df_R$Significant, df_R$AdjustedPValue < .05)
  }
})
