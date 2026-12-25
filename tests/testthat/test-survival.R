test_that("Kaplan-Meier estimates and the log-rank test agree with survival", {
  skip_if_not_installed("survival")
  df_Lung <- survival::lung
  df_Lung$event <- df_Lung$status == 2
  df_Lung$sex <- factor(df_Lung$sex, levels = c(2, 1), labels = c("Female", "Male"))
  attr(df_Lung$sex, "label") <- "Recorded sex"
  attr(df_Lung$time, "label") <- "Follow-up (days)"
  fit <- Survival_Analyze(df_Lung, "time", "event", method = "kaplan_meier",
    group_var = "sex", log_rank = TRUE, return_models = TRUE)
  expected <- survival::survfit(survival::Surv(time, event) ~ sex, df_Lung)
  test <- survival::survdiff(survival::Surv(time, event) ~ sex, df_Lung)
  expect_equal(fit$Results$Time, expected$time)
  expect_equal(fit$Results$AtRisk, expected$n.risk)
  expect_equal(fit$Results$Estimate, expected$surv)
  expect_equal(fit$Results$ConfLow, expected$lower)
  expect_equal(fit$Results$ConfHigh, expected$upper)
  expect_equal(fit$LogRank$PValue, test$pvalue)
  expect_equal(fit$Summary$Group, c("Female", "Male"))
  expect_equal(fit$Summary$N, c(90, 138))
  expect_equal(fit$Summary$Median, c(426, 270))
  expect_s3_class(fit$FormattedTable, "gt_tbl")
  expect_s3_class(fit$ModelSummaries, "survfit")
  p <- Survival_Plot(fit, show_log_rank = TRUE)
  expect_equal(p$labels$x, "Follow-up (days)")
  expect_equal(p$labels$colour, "Recorded sex")
  expect_no_warning(layers <- ggplot2::ggplot_build(p)$data)
  expect_setequal(layers[[2]]$colour, unname(SciDataPalette(2)))
  expect_equal(nrow(layers[[3]]), sum(expected$n.censor > 0))
  expect_equal(nrow(layers[[2]]), nrow(fit$Results) + 2)
  expect_equal(length(Survival_Plot(fit, censor = FALSE, conf_int = FALSE)$layers), 1)
})

test_that("survival handles tied times, missing observations and unreached medians", {
  skip_if_not_installed("survival")
  df_Test <- data.frame(days = c(0, 1, 1, 2, NA, 3, 4), event = c(1, 1, 0, 1, 0, NA, 0),
    arm = factor(c("A", "A", "B", "B", "A", "B", NA)))
  overall <- Survival_Analyze(df_Test, "days", "event", method = "kaplan_meier")
  expect_null(overall$LogRank)
  expect_equal(overall$Results$AtRisk, c(5, 4, 2, 1))
  expect_equal(overall$Results$Estimate, c(0.8, 0.6, 0.3, 0.3))
  expect_equal(overall$Diagnostics$ExcludedRows, 5:6)
  expect_error(Survival_Plot(overall, show_log_rank = TRUE), "log_rank")
  expect_no_warning(invisible(ggplot2::ggplot_build(Survival_Plot(overall))))
  df_Test$event <- factor(rep("No", 7), levels = c("No", "Yes"))
  grouped <- Survival_Analyze(df_Test, "days", "event", method = "kaplan_meier", group_var = "arm")
  expect_equal(grouped$Diagnostics$ExcludedRows, c(5L, 7L))
  expect_true(all(is.na(grouped$Summary$Median)))
  expect_true(all(grouped$Results$Estimate == 1))
  expect_error(Survival_Analyze(df_Test, "days", "event", group_var = "arm",
    method = "kaplan_meier", log_rank = TRUE), "observed events")
})

test_that("incompatible options cannot change the survival question silently", {
  skip_if_not_installed("survival")
  df_Test <- data.frame(days = 1:6, event = rep(0:1, 3), age = 51:56)
  expect_error(Survival_Analyze(df_Test, "days", "event", group_var = "age"), "kaplan_meier")
  expect_error(Survival_Analyze(df_Test, "days", "event", method = "kaplan_meier",
    group_var = "age"), "factor")
  expect_error(Survival_Analyze(df_Test, "days", "event", method = "kaplan_meier",
    covariates = "age"), "unadjusted")
  expect_error(Survival_Analyze(df_Test, "days", "event", method = "kaplan_meier",
    log_rank = TRUE), "two observed")
  expect_error(Survival_Analyze(df_Test, "days", "event", method = "kaplan_meier",
    CheckPH = TRUE), "Cox model")
  df_Test$days[1] <- -1
  expect_error(Survival_Analyze(df_Test, "days", "event", "age"), "non-negative")
  expect_error(Survival_Analyze(df_Test, "days", "event", method = "kaplan_meier"), "non-negative")
})

test_that("old Cox scripts retain the same model and plot the hazard ratio", {
  skip_if_not_installed("survival")
  df_Lung <- survival::lung
  df_Lung$event <- df_Lung$status == 2
  fit <- Survival_Analyze(df_Lung, "time", "event", "age", method = "cox")
  old <- suppressWarnings(MakeCoxRegressionTable(df_Lung, "time", "event", "age"))
  expect_equal(fit$Results, old$Results)
  expect_equal(Survival_Plot(fit)$labels$x, "Hazard ratio")
  expect_error(Survival_Plot(fit, censor = FALSE), "Kaplan-Meier")
})
