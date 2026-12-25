test_that("RCI uses an independent baseline regression for each follow-up", {
  set.seed(832)
  df_Wide <- data.frame(id = 1:30, x_BL = 1:30, x_FU6 = 1:30 + rnorm(30),
    x_FU12 = 20 + 2 * (1:30) + rnorm(30), x_RCI_FU6 = 77)
  df_Wide$x_FU6[6] <- NA_real_
  fit <- RCI_CreateObject(df_Wide, "x", "wide", "id", BaselineSpecifier = "_BL", FollowupSpecifier = "_FU")
  expect_equal(fit$Diagnostics$Scored, c(29L, 30L))
  expect_identical(fit$CombinedData[names(df_Wide)], df_Wide)
  expect_true("x_RCI_FU6_2" %in% fit$ScoreNames)
  expect_true(is.na(fit$CombinedData$x_RCI_FU6_2[6]))
  expect_equal(RCI_Project(df_Wide, fit)$RCIValues, fit$RCIValues)
  expect_equal(RCI_Project(df_Wide[1:4], fit)$ScoreNames, fit$ScoreNames)
  for (v in c("FU6", "FU12")) {
    df_Visit <- fit$RCIValues[fit$RCIValues$Visit == v, ]
    expected <- stats::lm(Followup ~ Baseline, data = df_Visit)
    expect_equal(df_Visit$RCI, unname(stats::residuals(expected) / stats::sigma(expected)))
    expect_equal(as.character(df_Visit$Classification) == "Stable", abs(df_Visit$RCI) < stats::qnorm(.975))
  }
  df_Long <- tidyr::pivot_longer(df_Wide, c("x_BL", "x_FU6", "x_FU12"),
    names_to = "visit", names_prefix = "x_", values_to = "x")
  Fit <- function(data, ...) RCI_CreateObject(data, "x", "long", "id", VisitColumn = "visit",
    BaselineVisit = "BL", VisitOrder = c("BL", "FU6", "FU12"), ...)
  long <- Fit(df_Long)
  expect_equal(long$RCIValues, fit$RCIValues)
  expect_true(all(is.na(long$Scores$x_RCI[df_Long$visit == "BL"])))
  df_New <- df_Long[1:3, ]
  df_New$x[2] <- 1e3
  projected <- RCI_Project(df_New, long, ReturnCombinedData = FALSE)
  expect_null(projected$CombinedData)
  expect_identical(projected$Models, long$Models)
  expect_equal(as.character(projected$RCIValues$Classification[1]), "Reliable Increase")
  expect_equal(projected$RCIValues$Predicted[1], long$RCIValues$Predicted[1])
  for (plot in projected$Plots) expect_silent(ggplot2::ggplot_build(plot$x))
  expect_error(Fit(rbind(df_Long, df_Long[1, ])), "Duplicate")
  expect_error(RCI_Project(rbind(df_Long, df_Long[2, ]), long), "Duplicate")
  df_New$id[1] <- NA
  expect_error(RCI_Project(df_New, long), "Missing")
  expect_error(Fit(df_Long, Confidence = 1), "Confidence")
  expect_error(Fit(df_Long, Method = "other"), "regression")
  df_Long$x <- df_Long$id
  expect_error(Fit(df_Long), "residual variation")
  df_Long$x[df_Long$visit == "BL"] <- 0
  expect_error(Fit(df_Long), "Constant baseline")
})

test_that("wide prefixes are literal and RCI works with renamed IDs and a small projection", {
  set.seed(133)
  df_Wide <- data.frame(id = 1:15, BL_a = 1:15, FU_a = rnorm(15))
  fit <- RCI_CreateObject(df_Wide, "a", "wide", "id", BaselineSpecifier = "BL_",
    FollowupSpecifier = "FU_", SpecifierPosition = "prefix", BaselineVisit = "BL")
  expect_equal(fit$Models$a$N, 15)
  names(df_Wide)[1] <- "person"
  projection <- RCI_Project(df_Wide[5, ], fit, id_var = "person")
  expect_equal(projection$RCIValues$person, 5)
  expect_equal(projection$RCIValues$RCI, fit$RCIValues$RCI[5])
})

test_that("normative scores protect old columns and isolate unseen categories", {
  skip_if_not_installed("broom")
  set.seed(82)
  df_Study <- data.frame(score = rnorm(40), age = 1:40, sex = factor(rep(c("A","B"), 20)),
    count = 1, ref = 1, predicted = 7, sigma_resid = 123, NormRaw = 100, NormT = 999, NormT_2 = 998)
  fit <- NormativeTScore_CreateModel(df_Study, "score", "count", c("age","sex"), "ref", 1,
    return_plots = FALSE, log_transform = FALSE)
  expect_equal(as.data.frame(fit$data[names(df_Study)]), df_Study)
  expect_equal(fit$data$NormPredicted, unname(stats::fitted(fit$model)))
  expect_equal(fit$data$NormZ, unname(stats::residuals(fit$model) / stats::sigma(fit$model)))
  df_Fresh <- NormativeTScore_Apply(df_Study[1:5], fit)
  expect_equal(df_Fresh$NormT_3, fit$data$NormT_3)
  df_New <- df_Study[1:5, ]
  df_New$sex <- c("A","B","C","B","A")
  df_New$age[4:5] <- c(200, NA)
  expect_warning(df_Result <- NormativeTScore_Apply(df_New, fit), "unseen")
  expect_equal(df_Result$NormT, rep(999, 5))
  expect_equal(df_Result$NormT_3[1:2], fit$data$NormT_3[1:2])
  expect_equal(df_Result$NormT_3[1:2], 50 + 10 * unname(stats::residuals(fit$model)[1:2]) / stats::sigma(fit$model))
  expect_true(all(is.na(df_Result$NormT_3[c(3, 5)])))
  expect_true(is.finite(df_Result$NormT_3[4]))
  diagnostics <- attr(df_Result, "Diagnostics")
  expect_equal(which(diagnostics$OutsideReferenceRange), 4)
  expect_equal(which(diagnostics$UnseenLevel), 3)
  expect_equal(which(diagnostics$MissingPredictor), 5)
  expect_equal(attr(df_Result, "ScoreNames")[["T"]], "NormT_3")
})

test_that("closest time preserves rows, respects direction and excludes incomplete keys", {
  day <- as.Date("2025-01-01")
  df_Left <- data.frame(id = c("A","B",NA,"C","D","A"), date = day + c(0,NA,0,0,0,0))
  df_Right <- data.frame(id = c("A","A","B",NA,"C"), date = day + c(1,-1,0,0,20), lab = 1:5)
  Match <- function(data = df_Right, ...) Merge_ByClosestTime(df_Left, data, "date", "date",
    keys = "id", max_time_difference = 14, ...)
  result <- Match()
  expect_equal(result$merged_dataframe$lab, c(2L, NA, NA, NA, NA, 2L))
  expect_equal(result$time_differences, c(-1,NA,NA,NA,NA,-1))
  expect_equal(Match(df_Right[5:1, ])$merged_dataframe, result$merged_dataframe)
  expect_equal(Match(ties = "later")$merged_dataframe$lab[1], 1L)
  expect_equal(Match(direction = "later")$time_differences[1], 1)
  expect_error(Match(ties = "error"), "Tied")
  expect_equal(result$Diagnostics$UnmatchedLeft, 2:5)
  expect_equal(which(result$Diagnostics$Matches$Reused), c(1,6))
  expect_equal(result$Diagnostics$MissingKeysRight, 4L)
  expect_equal(result$Diagnostics$RowsAdded, 0)
  expect_equal(result$Diagnostics$VariablesAdded, 2)
  expect_true(all(is.na(Match(df_Right[0, ])$time_differences)))
  df_A <- data.frame(time = as.POSIXct("2024-03-01", tz = "UTC") + c(0, 1e5))
  df_B <- data.frame(time = df_A$time + c(3600, 1))
  expect_equal(Merge_ByClosestTime(df_A, df_B, "time", "time")$time_differences, c(3600, 1))
  expect_equal(Merge_ByClosestTime(df_A[1,,drop = FALSE], df_B, "time", "time")$time_differences, 3600)
  expect_equal(Merge_ByClosestTime(df_A, df_B, "time", "time", time_units = "hours")$time_differences, c(1,1/3600))
})

test_that("safe merges distinguish valid keys from usable visits", {
  df_Visits <- data.frame(id = c("A", "B"), first = as.Date("2025-02-01"))
  df_Labs <- data.frame(id = c("A","B"), last = df_Visits$first + c(1,30))
  result <- Merge_SafeMerge(df_Visits, df_Labs, "id", "Lab visits", "closest_time",
    "first", "last", max_time_difference = 10)
  expect_equal(result$log$MatchRate, 0.5)
  expect_equal(result$validation$Diagnostics$UnmatchedLeft, 2L)
  expect_equal(result$validation$MergeStatus, "WARNING")
  df_Visits$id <- df_Labs$id <- c("A", NA)
  exact <- Merge_SafeMerge(df_Visits, df_Labs, "id", "Lab visits")
  expect_true(is.na(exact$data$last[2]))
  expect_equal(exact$validation$Diagnostics$MissingKeysLeft, 2L)
})

test_that("fragments retain incomplete keys separately and report disagreement", {
  df_Parts <- data.frame(subject = c("A","A",NA,NA,"B","B"), session = 1:6,
    date = as.Date("2020-02-01") + c(0,0,0,0,NA,NA), value = 1:6, other = c(NA, 4:8))
  expect_warning(df_Result <- Merge_FragmentedRecords(df_Parts), "Conflicting")
  expect_equal(nrow(df_Result), 5)
  expect_equal(df_Result$other[df_Result$subject %in% "A"], 4)
  expect_equal(attr(df_Result, "Diagnostics")$Conflicts$Variable, "value")
  expect_equal(attr(df_Result, "Diagnostics")$MissingKeysLeft, 3:6)
  expect_error(Merge_FragmentedRecords(df_Parts, conflicts = "error"), "Conflicting")
})

test_that("PCA component summaries use fitted loadings, names and labels", {
  skip_if_not_installed("gt")
  df_Data <- iris[1:4]
  attr(df_Data[[1]], "label") <- "Sepal length"
  fit <- PCA_CreateObject(df_Data, names(df_Data), n_components = 2,
    Mode = "omics", backend = "prcomp", rotate = "none")
  summary <- PCA_ExtractComponentSummary(fit, loading_threshold = 0, top_n = 2)
  for (component in fit$ScoreNames) {
    expected <- sort(abs(fit$LoadingTable[[component]]), decreasing = TRUE)[1:2]
    expect_equal(summary$LongTable$AbsLoading[summary$LongTable$Component == component], unname(expected))
  }
  expect_s3_class(summary$FormattedSummaryTable, "gt_tbl")
})
