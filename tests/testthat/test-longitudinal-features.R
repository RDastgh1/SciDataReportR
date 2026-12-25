MakeLongitudinalFeatureFixture <- function() {
  set.seed(681)
  df_Data <- expand.grid(ID = sprintf("P%02d", 1:24), Time = c(0, 1, 2), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  df_Data$Draw <- paste(df_Data$ID, df_Data$Time)
  df_Data$Group <- ifelse(as.integer(sub("P", "", df_Data$ID)) <= 12, "A", "B")
  df_Data$Covariate <- rep(rnorm(24), 3)
  subject_effect <- rep(rnorm(24), 3)
  df_Data$Feature1 <- 1 + 0.4 * df_Data$Time + 0.3 * df_Data$Covariate + subject_effect + rnorm(nrow(df_Data), sd = 0.5)
  df_Data$Feature2 <- -0.2 * df_Data$Time + subject_effect + rnorm(nrow(df_Data), sd = 0.7)
  df_Data$Feature2[1:3] <- NA_real_
  df_Data
}

test_that("wide compatibility profile matches direct REML coefficient models", {
  skip_if_not_installed("lmerTest")
  df_Data <- MakeLongitudinalFeatureFixture()
  result <- suppressMessages(FitLongitudinalMixedModels(df_Data, "ID", "Draw", "Time", profile = "wide",
    feature_vars = c("Feature1", "Feature2"), group_var = "Group", covariates = "Covariate"))
  for (feature in c("Feature1", "Feature2")) {
    df_Model <- df_Data[!is.na(df_Data[[feature]]), ]
    df_Model$.Value <- df_Model[[feature]]
    direct <- suppressMessages(lmerTest::lmer(.Value ~ Time + Group + Time:Group + Covariate + (1 | ID), data = df_Model, REML = TRUE))
    df_Coefficients <- as.data.frame(summary(direct)$coefficients)
    df_Result <- result$Results[result$Results$Variable == feature, ]
    expect_equal(df_Result$Term, rownames(df_Coefficients))
    expect_equal(df_Result$Estimate, df_Coefficients$Estimate, ignore_attr = TRUE)
    expect_equal(df_Result$PValue, df_Coefficients[["Pr(>|t|)"]], ignore_attr = TRUE)
  }
  for (term in unique(result$Results$Term)) {
    df_Term <- result$Results[result$Results$Term == term, ]
    expect_equal(df_Term$FDR, p.adjust(df_Term$PValue, "BH"))
  }
  alternate <- suppressMessages(FitLongitudinalMixedModels(df_Data, "ID", "Draw", "Time", profile = "wide",
    feature_vars = c("Feature1", "Feature2"), group_var = "Group", covariates = "Covariate",
    adjust_method = "none"))
  expect_equal(alternate$Results$FDR, result$Results$FDR)
  expect_equal(alternate$Results$AdjustedPValue, alternate$Results$PValue)
  expect_identical(unique(result$Results$Test), "Coefficient t-test")
  expect_equal(result$Diagnostics$Coverage, result$Coverage)
  expect_true(result$Metadata$REML)
  expect_equal(result$Metadata$TermTest, "coefficient")
})

test_that("long compatibility profile matches direct ML Type III tests and audits assays", {
  skip_if_not_installed("lmerTest")
  df_Wide <- MakeLongitudinalFeatureFixture()
  df_Long <- tidyr::pivot_longer(df_Wide, cols = c("Feature1", "Feature2"), names_to = "Feature", values_to = "Value")
  df_Long$Assay <- "assayed"
  df_Long$Assay[1] <- "not_assayed"
  result <- suppressMessages(FitLongitudinalMixedModels(df_Long, "ID", "Draw", "Time", profile = "long",
    feature_var = "Feature", value_var = "Value", group_var = "Group", covariates = "Covariate", assay_status = "Assay"))
  df_Model <- df_Long[df_Long$Feature == "Feature1" & df_Long$Assay != "not_assayed" & is.finite(df_Long$Value), ]
  df_Model$PatientID <- factor(df_Model$ID)
  df_Model$Group <- factor(df_Model$Group)
  df_Model$.Value <- df_Model$Value
  direct <- suppressMessages(lmerTest::lmer(.Value ~ Time + Group + Time:Group + Covariate + (1 | PatientID), data = df_Model, REML = FALSE))
  df_Anova <- as.data.frame(anova(direct, type = 3))
  df_Result <- result$Results[result$Results$Variable == "Feature1", ]
  expect_equal(df_Result$Term, rownames(df_Anova))
  expect_equal(df_Result$FStatistic, df_Anova[["F value"]], ignore_attr = TRUE)
  expect_equal(df_Result$PValue, df_Anova[["Pr(>F)"]], ignore_attr = TRUE)
  expect_equal(result$Coverage$NUnassayed[result$Coverage$Variable == "Feature1"], 1)
  expect_equal(result$Coverage$NAssayedMissing[result$Coverage$Variable == "Feature2"], 3)
  expect_false(result$Metadata$REML)
  expect_identical(unique(result$Results$Test), "Type III F-test")
  expect_equal(result$Metadata$TermTest, "type3")
  expect_error(FitLongitudinalMixedModels(rbind(df_Long, df_Long[1, ]), "ID", "Draw", "Time", profile = "long", feature_var = "Feature", value_var = "Value"), "Duplicate")
})

test_that("long models report sparse and failed features without losing other results", {
  skip_if_not_installed("lmerTest")
  df_Data <- MakeLongitudinalFeatureFixture()
  df_Long <- tidyr::pivot_longer(df_Data, cols = c("Feature1", "Feature2"), names_to = "Feature", values_to = "Value")
  df_Long$Value[df_Long$Feature == "Feature2" & df_Long$ID != "P01"] <- NA_real_
  result <- suppressMessages(FitLongitudinalMixedModels(df_Long, "ID", "Draw", "Time", profile = "long", feature_var = "Feature", value_var = "Value"))
  expect_true(any(result$Results$Variable == "Feature1"))
  expect_equal(result$Failures$Status[result$Failures$Variable == "Feature2"], "sparse")
  expect_error(FitLongitudinalMixedModels(df_Long, "ID", "Draw", "Time", profile = "long", feature_var = "Feature", value_var = "Value", reml = NA), "reml")
})
