test_that("feature scaling uses the declared observations for logistic models", {
  set.seed(917)
  df_Data <- data.frame(
    outcome = factor(sample(c("control", "case"), 100, TRUE), levels = c("control", "case")),
    feature = rnorm(100), covariate = rnorm(100)
  )
  df_Data$covariate[1:15] <- NA
  df_Data$feature[16:20] <- NA
  for (sample_type in c("model_complete", "feature_observed")) {
    result <- MakeUnivariateRegressionTable(
      data = df_Data, outcome_vars = "outcome", predictor_vars = "feature",
      covariates = "covariate", standardize = TRUE,
      standardization_sample = sample_type, return_models = TRUE
    )
    df_Sample <- if (sample_type == "model_complete") df_Data[complete.cases(df_Data), ] else df_Data
    feature_sd <- sd(df_Sample$feature, na.rm = TRUE)
    covariate_sd <- sd(df_Sample$covariate, na.rm = TRUE)
    df_Model <- df_Data
    df_Model$feature <- (df_Model$feature - mean(df_Sample$feature, na.rm = TRUE)) / feature_sd
    df_Model$covariate <- (df_Model$covariate - mean(df_Sample$covariate, na.rm = TRUE)) / covariate_sd
    fit <- glm(outcome ~ feature + covariate, data = df_Model, family = binomial())
    df_Scaling <- result$Metadata$Scaling
    expect_equal(df_Scaling$SD[df_Scaling$Variable == "feature"], feature_sd)
    expect_equal(df_Scaling$N[df_Scaling$Variable == "feature"], sum(!is.na(df_Sample$feature)))
    expect_equal(result$Results$Estimate, unname(exp(coef(fit)["feature"])))
    expect_equal(result$Results$N, nobs(fit))
    expect_equal(result$Metadata$Outcomes$EventLevel, "case")
  }
})

test_that("invalid standardization samples are rejected", {
  df_Data <- data.frame(outcome = c(0, 1, 0, 1), feature = 1:4)
  expect_error(MakeUnivariateRegressionTable(df_Data, "outcome", "feature",
    standardization_sample = "unknown"), "arg")
})

test_that("outcome direction and model failures are recorded", {
  set.seed(721)
  df_Data <- data.frame(outcome = factor(sample(c("control", "case"), 80, TRUE),
    levels = c("control", "case")), feature = rnorm(80), constant = 1)
  first <- suppressWarnings(MakeUnivariateRegressionTable(df_Data, "outcome", c("feature", "constant"),
    standardize = TRUE, fdr_scope = "per_outcome"))
  expect_equal(first$Metadata$AnalysisSettings$fdr_scope, "per_outcome")
  expect_true(any(first$Metadata$ModelDiagnostics$Status == "failed"))
  df_Data$outcome <- relevel(df_Data$outcome, ref = "case")
  second <- MakeUnivariateRegressionTable(df_Data, "outcome", "feature", standardize = TRUE)
  expect_equal(second$Metadata$Outcomes$EventLevel, "control")
  expect_equal(first$Results$Estimate[first$Results$Predictor == "feature"] * second$Results$Estimate, 1, tolerance = 1e-7)
})
