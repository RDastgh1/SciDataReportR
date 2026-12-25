test_that("literal merge keys protect leading zeros, precision and missing rows", {
  df_Left <- data.frame(id = c("001", "1", "9007199254740993", "9007199254740992"))
  df_Right <- data.frame(id = rev(df_Left$id), value = 4:1)
  joined <- Merge_SafeMerge(df_Left, df_Right, "id", "ID check")
  expect_identical(joined$data$id, df_Left$id)
  expect_identical(joined$data$value, 1:4)
  expect_error(Merge_SafeMerge(df_Left, df_Right, "id", "ID check",
    key_parser = list(id = as.numeric)), "collision")
  mixed <- HarmonizeMergeKeys(df_Left, data.frame(id = 1L), "id")
  expect_identical(which(mixed$left$id %in% mixed$right$id), 2L)
  expect_error(HarmonizeMergeKeys(df_Left, df_Right, "id", list(id = function(x) x[1])), "one value")
  df_Binary <- data.frame(a = c(0, 1, NA), b = c(1, 1, NA), c = NA)
  expect_identical(GetBinaryVars(df_Binary, Revalued = FALSE), "a")
  expect_identical(GetBinaryVars(df_Binary, Revalued = FALSE, count_missing = TRUE), "b")
})

test_that("wide RCI maps exact visits and reuses the map for projection", {
  set.seed(121)
  df_Data <- data.frame(id = 1:20, CRP_BL = 1:20, CRP_FU6 = 1:20 + rnorm(20), CRP_FU6_flag = 1)
  expect_warning(fit <- RCI_CreateObject(df_Data, "CRP", "wide", "id",
    BaselineSpecifier = "_BL", FollowupSpecifier = "_FU"), "CRP_FU6_flag")
  expect_identical(fit$Diagnostics$Visit, "FU6")
  map <- list(CRP = c(BL = "CRP_BL", March = "CRP_FU6"))
  mapped <- RCI_CreateObject(df_Data, "CRP", "wide", "id", BaselineVisit = "BL", visit_map = map)
  expect_equal(mapped$RCIValues$RCI, fit$RCIValues$RCI)
  expect_error(RCI_CreateObject(df_Data, "CRP", "wide", "id", BaselineVisit = "BL",
    visit_map = list(CRP = c(BL = "CRP_BL", FU = "CRP_BL"))), "unique")
  df_Data$CRP_BL[4] <- 30
  projected <- RCI_Project(df_Data, mapped)
  expect_equal(projected$Diagnostics$Visit, "March")
  expect_equal(projected$Diagnostics$OutsideReferenceRows, 4L)
  expect_equal(mapped$Diagnostics$Overview$Participants, 20)
  expect_warning(old <- RCI_Project(df_Data, Object = mapped), "deprecated")
  expect_equal(projected$Scores, old$Scores)
  expect_error(RCI_Project(df_Data, object = mapped, Object = mapped), "only one")
})

test_that("date ordering uses the event sequence, with tied visits rejected", {
  df_Data <- data.frame(id = "A", visit = c(4, 2, 1, 3), date = as.Date("2026-01-01") + 0:3,
    status = c(0, 1, 1, 1))
  summary <- SummarizeTransitions(df_Data, id, visit, status, date_var = date, x_axis_type = "date")
  expect_equal(summary$condition_summary$n_sustained_after_development, 1)
  expect_equal(summary$participant_summary$first_positive_time, 2)
  expect_error(SummarizeTransitions(rbind(df_Data, df_Data[1, ]), id, visit, status), "Duplicate")
  df_Data$group <- " "
  change <- PrepareVisitChanges(df_Data, "id", "visit", "group", "status", factor("1"), 2)
  expect_equal(change$Audit$MissingGroupIDs, "A")
})

test_that("coverage counts model rows and numeric labels retain their values", {
  skip_if_not_installed("lmerTest")
  set.seed(21)
  df_Data <- expand.grid(id = 1:16, draw = 1:3)
  df_Data$time <- factor(df_Data$draw * 10)
  df_Data$marker <- "CRP"
  df_Data$value <- factor(10 * df_Data$id + sample(1:9, 48, replace = TRUE))
  df_Data$age <- rep(rnorm(16), 3)
  df_Data$age[1:2] <- c(Inf, NA)
  Fit <- function(x) FitLongitudinalMixedModels(x, "id", "draw", "time", "long",
    feature_var = "marker", value_var = "value", covariates = "age")
  model <- Fit(df_Data)
  expect_equal(model$ModelData$.Value, as.numeric(as.character(df_Data$value)))
  expect_equal(model$ModelData$Time, df_Data$draw * 10)
  expect_equal(model$Coverage$Observed, 48)
  expect_equal(model$Coverage$Measurements, 46)
  expect_equal(stats::nobs(model$Models$CRP), 46)
  expect_equal(model$Diagnostics$Overview$Participants, 16)
  df_Data$value <- factor("text")
  expect_error(Fit(df_Data), "numeric")
})

test_that("positive levels and attainable cutoffs agree with observed counts", {
  set.seed(55)
  df_Data <- data.frame(y = rep(c(2, 10), each = 30), x = rnorm(60, rep(c(2, 1), each = 30)))
  result <- Biomarker_EvaluatePerformance(df_Data, "y", "x", raw_direction = "lower",
    ThresholdMethod = "sensitivity", ThresholdValue = .83, verbose = FALSE, CIBootstrapR = 10)
  raw <- result$RawBiomarkerThreshold
  expect_equal(result$Metadata$PositiveLevel, "10")
  expect_equal(raw$Direction, "<=")
  expect_gte(raw$Sensitivity, .83)
  expect_equal(raw$Sensitivity, mean(df_Data$x[df_Data$y == 10] <= raw$Threshold))
  expect_equal(raw$Specificity, mean(df_Data$x[df_Data$y == 2] > raw$Threshold))
  expect_true(all(result$ThresholdTable$Direction[result$ThresholdTable$Source == "Model probability"] == ">="))
  expect_equal(ScidrDiagnosticResolveLevels(df_Data$y, "y", c(other = 2), "Outcome")$positive, "10")
  expect_error(ScidrCheckPositiveLevels(c(2, 10), "y"), "single")
  expect_equal(.BiomarkerDiagnostic(c(1, 0), c(TRUE, FALSE), .95)$LRPositive, Inf)
  skip_if_not_installed("gt")
  df_Data$test <- df_Data$x <= raw$Threshold
  lr <- DiagnosticLR_CreateTable(df_Data, "y", "test", confidence_level = .9)
  expect_equal(lr$BinarySummary$LRPositive, raw$LRPositive)
  expect_equal(lr$BinarySummary$LRNegative, raw$LRNegative)
  expect_true(any(grepl("90% CI", names(lr$FormattedTable[["_data"]]), fixed = TRUE)))
})

test_that("diagnostics retain test families, unavailable counts and exclusions", {
  df_Data <- iris
  df_Data$Sepal.Length[1] <- NA
  table <- MakeComparisonTable(df_Data, "Species", c("Sepal.Length", "Petal.Length"))
  review <- table$Diagnostics
  expect_equal(review$Overview$InputRows, 150)
  expect_equal(review$Adjustment$NTests, 2)
  expect_equal(sum(review$Coverage$Excluded), 1)
  expect_true(is.na(review$Overview$Participants))
  expect_warning(expect_warning(fit <- PCA_CreateObject(df_Data, names(iris)[1:4], n_components = 2, Mode = "omics",
    backend = "prcomp", rotate = "none", MissingDataStrategy = "complete_cases"), "missingness above"), "missing values")
  expect_equal(fit$Diagnostics$ExcludedRows, 1)
  expect_true(is.data.frame(review$Coverage))
  expect_identical(review$Coverage$Complete, table$Diagnostics$Complete)
})

test_that("binary outcome order and unused levels agree across models", {
  y <- factor(c("case", "control", "control", "case"), levels = c("unused", "control", "case"))
  multi <- ScidrPrepareBinaryOutcome(y, "outcome")
  single <- ScidrUnivariatePrepareOutcome(y, "outcome", "logistic")
  expect_equal(multi$Levels, c("control", "case"))
  expect_equal(multi$Value, c(1L, 0L, 0L, 1L))
  expect_equal(single$EventLevel, multi$Levels[2])
  expect_equal(ScidrDiagnosticResolveLevels(y, "outcome", NULL, "Outcome")$positive, single$EventLevel)
  df_Data <- transform(iris, ID = seq_len(nrow(iris)))
  table <- MakeComparisonTable(df_Data, "Species", "Sepal.Length", id_var = "ID")
  expect_equal(table$Diagnostics$Overview$Participants, 150)
})
