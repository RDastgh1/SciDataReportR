test_that("individual feature mediation matches the mediation engine", {
  skip_if_not_installed("mediation")
  set.seed(456)
  df_Data <- data.frame(exposure = rbinom(100, 1, 0.5), covariate = rnorm(100))
  df_Data$mediator <- 0.5 * df_Data$exposure + rnorm(100)
  df_Data$outcome <- 0.2 * df_Data$exposure + 0.5 * df_Data$mediator + rnorm(100)
  df_Data$mediator[1:4] <- NA
  df_Data$missing <- NA_real_
  result <- Mediation_AnalyzeFeatures(df_Data, "exposure", c("mediator", "missing"), "outcome", covariates = "covariate", control_value = 0, treat_value = 1, sims = 50, seed = 42, include_proportion = TRUE)
  df_Model <- df_Data[complete.cases(df_Data[c("exposure", "mediator", "outcome", "covariate")]), c("exposure", "mediator", "outcome", "covariate")]
  names(df_Model) <- c("Exposure", "Mediator", "Outcome", "Covariate1")
  fit_m <- lm(Mediator ~ Exposure + Covariate1, data = df_Model)
  fit_y <- lm(Outcome ~ Exposure + Mediator + Covariate1, data = df_Model)
  set.seed(42)
  direct <- mediation::mediate(fit_m, fit_y, treat = "Exposure", mediator = "Mediator", control.value = 0, treat.value = 1, sims = 50, boot = FALSE)
  expect_equal(result$Results$IndirectEffect[1], unname(direct$d.avg))
  expect_equal(result$Results$IndirectLow[1], unname(direct$d.avg.ci[1]))
  expect_equal(result$Results$ProportionMediated[1], unname(direct$n.avg))
  expect_equal(result$Results$N[1], nrow(df_Model))
  expect_equal(result$Results$Status[2], "failed")
  expect_equal(result$Results$PValueAdjusted[1], p.adjust(direct$d.avg.p, "BH", n = 2))
})

test_that("binary mediation uses the declared positive outcome and probability scale", {
  skip_if_not_installed("mediation")
  set.seed(731)
  df_Data <- data.frame(exposure = rbinom(120, 1, 0.5), mediator = rnorm(120))
  df_Data$outcome <- factor(ifelse(runif(120) < plogis(-0.4 + 0.5 * df_Data$exposure + 0.4 * df_Data$mediator), "case", "control"), levels = c("control", "case"))
  result <- Mediation_AnalyzeFeatures(df_Data, "exposure", "mediator", "outcome", outcome_type = "binary", positive = "case", control_value = 0, treat_value = 1, sims = 50, seed = 73)
  df_Model <- data.frame(Exposure = df_Data$exposure, Mediator = df_Data$mediator, Outcome = as.integer(df_Data$outcome == "case"))
  fit_m <- lm(Mediator ~ Exposure, data = df_Model)
  fit_y <- glm(Outcome ~ Exposure + Mediator, data = df_Model, family = binomial())
  set.seed(73)
  direct <- mediation::mediate(fit_m, fit_y, treat = "Exposure", mediator = "Mediator", control.value = 0, treat.value = 1, sims = 50)
  expect_equal(result$Results$IndirectEffect, unname(direct$d.avg))
  expect_equal(result$Metadata$EffectScale, "probability difference")
  expect_error(Mediation_AnalyzeFeatures(df_Data, "exposure", "mediator", "outcome", outcome_type = "binary", positive = "unknown", control_value = 0, treat_value = 1), "positive")
})

test_that("joint feature mediation agrees with direct medflex model", {
  skip_if_not_installed("medflex")
  set.seed(457)
  df_Data <- data.frame(exposure = rbinom(100, 1, 0.5), mediator1 = rnorm(100), mediator2 = rnorm(100), outcome = rnorm(100))
  result <- Mediation_AnalyzeJointFeatures(df_Data, "exposure", c("mediator1", "mediator2"), "outcome", n_boot = 20, seed = 11)
  expect_true(is.na(result$Error), info = result$Error)
  df_Model <- df_Data
  names(df_Model) <- c("Exposure", "Mediator1", "Mediator2", "Outcome")
  set.seed(11)
  imputation_formula <- Outcome ~ Exposure + Mediator1 + Mediator2
  df_Expanded <- do.call(medflex::neImpute, list(object = imputation_formula, family = gaussian(), nMed = 2L, data = df_Model))
  effect_formula <- Outcome ~ Exposure0 + Exposure1
  environment(effect_formula)$expData <- df_Expanded
  fit <- do.call(medflex::neModel, list(formula = effect_formula, family = gaussian(), expData = df_Expanded, se = "bootstrap", nBoot = 20, progress = FALSE))
  direct <- as.data.frame(summary(fit)$coefficients)
  expect_equal(result$Results$Estimate, direct$Estimate, ignore_attr = TRUE)
  expect_equal(result$Results[["Std. Error"]], direct[["Std. Error"]], ignore_attr = TRUE)
  expect_equal(result$Effects$Estimate[3], sum(coef(fit)[c("Exposure0", "Exposure1")]), ignore_attr = TRUE)
  expect_equal(result$Effects$StdError[3], sqrt(sum(vcov(fit)[c("Exposure0", "Exposure1"), c("Exposure0", "Exposure1")])), ignore_attr = TRUE)
  expect_equal(result$Audit$Included, 100)
})

test_that("joint binary mediation records its reference, scale, and missing sample", {
  skip_if_not_installed("medflex")
  set.seed(459)
  df_Data <- data.frame(exposure = rbinom(100, 1, 0.5), mediator1 = rnorm(100), mediator2 = rnorm(100), outcome = factor(sample(c("control", "case"), 100, TRUE)))
  df_Data$mediator2[1:5] <- NA
  result <- Mediation_AnalyzeJointFeatures(df_Data, "exposure", c("mediator1", "mediator2"), "outcome", outcome_type = "binary", positive = "case", n_boot = 20, seed = 10)
  expect_true(is.na(result$Error), info = result$Error)
  expect_equal(result$Audit$Included, 95)
  expect_equal(result$Metadata$EffectScale, "log odds")
  expect_equal(result$Metadata$Positive, "case")
  expect_error(Mediation_AnalyzeJointFeatures(df_Data, "exposure", "mediator1", "outcome", outcome_type = "binary", positive = "other", n_boot = 20), "positive")
})
