test_that("calibration retains tied probabilities and ignores row order", {
  df_Data <- data.frame(y = rep(0:1, c(45, 15)), marker = 0)
  df_Data <- rbind(df_Data, data.frame(y = rep(0:1, c(5, 15)), marker = 1))
  Fit <- function(data) Biomarker_EvaluatePerformance(data, "y", "marker",
    CalibrationGroups = 2, CIBootstrapR = 0, verbose = FALSE)
  original <- Fit(df_Data)
  reversed <- Fit(df_Data[80:1, ])
  expect_equal(original$CalibrationData, reversed$CalibrationData)
  expect_equal(original$CalibrationData$N, c(60, 20))
  expect_equal(original$CalibrationData$ObservedRate, c(.25, .75))
  expect_equal(original$CalibrationData$MeanPredicted, c(.25, .75))
  expect_error(Biomarker_EvaluatePerformance(df_Data, "y", "y"), "distinct")
  expect_error(Biomarker_EvaluatePerformance(df_Data, "y", "marker", "y"), "distinct")
  expect_error(Biomarker_EvaluatePerformance(df_Data, "y", "marker", "marker"), "distinct")
  screen <- Biomarker_ScreenPerformance(df_Data, "y", c("marker", "y"), CIBootstrapR = 0)
  expect_equal(screen$PerformanceTable$Biomarker, "marker")
  expect_equal(screen$FailureTable$Biomarker, "y")
})

test_that("validation does not report successful estimates from unreliable models", {
  set.seed(57)
  df_Data <- data.frame(y = rep(0:1, 40), x = rnorm(80))
  df_Data$copy <- df_Data$x
  df_Data$perfect <- df_Data$y
  df_Data$quasi <- ifelse(df_Data$y == 1, 1, rep(c(0, 0, 1, 1), 20))
  for (variable in c("copy", "perfect", "quasi")) {
    for (method in c("cross_validation", "bootstrap")) {
      fit <- suppressWarnings(Biomarker_EvaluatePerformance(df_Data, "y", "x", variable,
        Validation = method, BootstrapR = 12, CVFolds = 4, CIBootstrapR = 0, verbose = FALSE))
      expect_equal(fit$PerformanceTable$Status[[3]], "unreliable")
      affected <- subset(fit$Validation, Model == "Adjusted")
      expect_equal(nrow(affected), 2)
      expect_true(all(affected$Status == "unavailable"))
      expect_true(all(is.na(affected$Validated)))
      expect_true(all(is.na(subset(fit$Results, Model == "Adjusted")$PValue)))
    }
  }
})

test_that("a novel factor level only affects the relevant predictions and models", {
  set.seed(822)
  df_Data <- data.frame(y = rnorm(80), x = rnorm(80), site = rep(c("A", "B"), 40))
  df_Data$site[1] <- "C"
  Fit <- function(method) Biomarker_EvaluatePerformance(df_Data, "y", "x", "site",
    Validation = method, CVFolds = 4, BootstrapR = 40, CIBootstrapR = 0)
  cv <- Fit("cross_validation")
  df_Adjusted <- subset(cv$ValidationPredictions, Model == "Adjusted")
  expect_equal(df_Adjusted$Row[!df_Adjusted$Usable], 1L)
  expect_true(all(subset(cv$Validation, Model == "Adjusted")$Status == "partial"))
  expect_true(all(subset(cv$Validation, Model == "Biomarker")$Status == "ok"))
  expect_true(any(grepl("Unseen", cv$ValidationDetails$Note)))
  boot <- Fit("bootstrap")
  expect_true(all(subset(boot$Validation, Model == "Adjusted")$Status == "partial"))
  expect_true(all(subset(boot$Validation, Model == "Biomarker")$Successful == 40L))
  df_Data$y <- rep(0:1, 40)
  df_Data$site <- rep(c("A", "A", "B", "B"), 20)
  df_Data$site[1] <- "C"
  binary <- suppressWarnings(Fit("cross_validation"))
  expect_true(all(subset(binary$Validation, Model == "Adjusted")$Status == "unavailable"))
  expect_true(all(subset(binary$Validation, Model == "Biomarker")$Status == "ok"))
})

test_that("resampling keeps repeated visits together and validation agrees with independent fits", {
  set.seed(234)
  df_Data <- data.frame(id = rep(sprintf("%03d", 1:40), each = 2),
    y = rnorm(80), x = rnorm(80), age = rnorm(80))
  df_Data$x[2] <- NA_real_
  df_Data$age[5] <- Inf
  before <- .Random.seed
  model <- Biomarker_EvaluatePerformance(df_Data, "y", "x", "age", Validation = "cross_validation",
    id_var = "id", CVFolds = 5, CIBootstrapR = 12, seed = 63)
  expect_identical(.Random.seed, before)
  expect_equal(model$Metadata$NParticipants, 40)
  expect_equal(model$Diagnostics$ExcludedRows, c(2, 5))
  df_Out <- subset(model$ValidationPredictions, Model == "Adjusted")
  expect_equal(df_Out$Row, setdiff(1:80, c(2, 5)))
  expect_true(all(vapply(split(df_Out$Fold, df_Data$id[df_Out$Row]),
    function(x) length(unique(x)) == 1L, logical(1))))
  for (k in 1:5) {
    test <- df_Out$Fold == k
    fit <- stats::lm(y ~ x + age, df_Data[df_Out$Row[!test], ])
    observed <- stats::predict(fit, df_Data[df_Out$Row[test], ])
    expect_equal(df_Out$OutOfFoldPrediction[test], unname(observed))
  }
  screen <- Biomarker_ScreenPerformance(df_Data, "y", "x", "age", id_var = "id",
    Validation = "cross_validation", CVFolds = 5, CIBootstrapR = 0, seed = 63)
  expect_equal(screen$Validation$Validated, model$Validation$Validated)
  expect_equal(screen$PerformanceTable$NParticipants, 40)
  expect_equal(screen$Diagnostics$ExcludedRows, c(2, 5))
  df_Complete <- df_Data[df_Out$Row, ]
  boot <- Biomarker_EvaluatePerformance(df_Complete, "y", "x", "age", Validation = "bootstrap",
    id_var = "id", BootstrapR = 25, CIBootstrapR = 0, seed = 63)
  set.seed(63)
  delta <- replicate(25, {
    draw <- sample(sort(unique(df_Complete$id)), replace = TRUE)
    df_Boot <- df_Complete[unlist(lapply(draw, function(id) which(df_Complete$id == id))), ]
    fit <- stats::lm(y ~ x + age, df_Boot)
    mean(abs(stats::residuals(fit))) - mean(abs(df_Complete$y - stats::predict(fit, df_Complete)))
  })
  expect_equal(subset(boot$Validation, Model == "Adjusted" & Metric == "MAE")$Optimism, mean(delta))
  small <- Biomarker_EvaluatePerformance(df_Complete, "y", "x", "age", Validation = "cross_validation",
    id_var = "id", CVFolds = 41, CIBootstrapR = 0)
  expect_equal(nrow(small$Validation), 9)
  expect_true(all(small$Validation$Status == "unavailable"))
  df_Data$id[2] <- " "
  expect_error(Biomarker_EvaluatePerformance(df_Data, "y", "x", id_var = "id"), "participant ID")
})

test_that("penalized models group visits after complete-case removal", {
  skip_if_not_installed("glmnet")
  set.seed(572)
  df_Data <- data.frame(id = rep(1:45, each = 2), y = rnorm(90),
    x = rnorm(90), z = rnorm(90), group = factor(rep(1:3, each = 30)))
  df_Data$x[9] <- NA_real_
  for (outcome in c("y","group")) {
    fit <- MultivariableRegressionTable(df_Data, outcome, c("x","z"),
      Method = "ridge", CVFolds = 3, id_var = "id")
    fold <- fit$Metadata$AnalysisSettings$Tuning[[outcome]]$Fold
    expect_equal(length(fold), 89)
    expect_true(all(vapply(split(fold, df_Data$id[-9]), function(x) length(unique(x)) == 1L, logical(1))))
    expect_equal(fit$Diagnostics$ExcludedRows, 9)
  }
})

test_that("exclusions reflect actual scores, retaining baseline and extrapolation information", {
  set.seed(71)
  df_Study <- data.frame(score = rnorm(60, 50, 3), count = sample(1:5, 60, replace = TRUE),
    age = runif(60, 30, 65), ref = 1, NormT = 99)
  df_Study$score[1:2] <- c(NA, 0)
  fit <- suppressWarnings(NormativeTScore_CreateModel(df_Study, "score", "count", "age", "ref", 1,
    return_plots = FALSE, log_transform = TRUE))
  expect_equal(fit$Diagnostics$ExcludedRows, 1:2)
  df_New <- df_Study[1:5, ]
  df_New$age[3] <- 94
  scored <- suppressWarnings(NormativeTScore_Apply(df_New, fit))
  review <- attr(scored, "Diagnostics")
  expect_equal(review$Overview$ExcludedRows, 2)
  expect_equal(review$ExcludedRows, which(is.na(scored$NormT_2)))
  expect_equal(which(review$Coverage$MissingMeasurement), 1)
  expect_equal(which(review$Coverage$InvalidTransform), 2)
  expect_equal(review$OutsideReferenceRows, 3)
  df_Long <- data.frame(id = rep(1:30, 2), visit = rep(c("BL", "FU"), each = 30),
    x = rep(1:30, 2) + rnorm(60))
  df_Long$x[31] <- NA_real_
  rci <- RCI_CreateObject(df_Long, "x", "long", "id", VisitColumn = "visit", BaselineVisit = "BL")
  expect_equal(rci$Diagnostics$ExcludedRows, 31L)
  expect_equal(rci$Diagnostics$BaselineRows, 1:30)
  df_Data <- iris
  df_Data$Petal.Width[1:2] <- NA_real_
  df_Data$Petal.Length[2] <- NA_real_
  comparison <- MakeComparisonTable(df_Data, "Species", c("Petal.Width", "Petal.Length"))
  expect_equal(comparison$Diagnostics$ExcludedRows, 2L)
  regression <- MakeUnivariateRegressionTable(df_Data, "Sepal.Length", c("Petal.Width", "Petal.Length"))
  expect_equal(regression$Diagnostics$ExcludedRows, 2L)
})

test_that("participant bootstrap intervals agree with grouped AUC resampling", {
  set.seed(26)
  df_Data <- data.frame(id = rep(1:32, each = 3), marker = rnorm(96), outcome = rep(0:1, 48))
  fit <- Biomarker_EvaluatePerformance(df_Data, "outcome", "marker", id_var = "id",
    CIBootstrapR = 40, seed = 90, verbose = FALSE)
  set.seed(90)
  estimates <- replicate(40, {
    draw <- sample.int(32, replace = TRUE)
    rows <- unlist(lapply(draw, function(id) which(df_Data$id == id)))
    as.numeric(pROC::auc(df_Data$outcome[rows], fit$Predictions$BiomarkerPrediction[rows],
      levels = 0:1, direction = "<", quiet = TRUE))
  })
  ci <- unname(stats::quantile(estimates, c(.025, .975)))
  expect_equal(fit$PerformanceTable$AUC_Lower[1], ci[1])
  expect_equal(fit$PerformanceTable$AUC_Upper[1], ci[2])
})

test_that("one-record mediation workflows reject duplicated participant IDs", {
  df_Data <- data.frame(id = c(1, 1, 2), x = 0:2, m = 1:3, y = 2:4)
  if (requireNamespace("mediation", quietly = TRUE)) {
    expect_error(Mediation_AnalyzeFeatures(df_Data, "x", "m", "y", control_value = 0,
      treat_value = 1, bootstrap = TRUE, id_var = "id"), "one row per participant")
  }
  if (requireNamespace("medflex", quietly = TRUE)) {
    expect_error(Mediation_AnalyzeJointFeatures(df_Data, "x", "m", "y", id_var = "id"),
      "one row per participant")
  }
})

test_that("optional packages have explicit fallback paths", {
  Without <- function(fun, packages) {
    environment(fun) <- list2env(list(requireNamespace = function(package, ...) {
      if (package %in% packages) return(FALSE)
      base::requireNamespace(package, ...)
    }), parent = environment(fun))
    fun
  }
  expect_true(is.na(Without(.ClusterSystemMemory, "ps")()$available_bytes))
  df_Data <- data.frame(x = c(NA, 1:49), age = seq_len(50))
  flags <- character()
  setup <- list(variables = c("x", "age"), labels = c(x = "Test", age = "Age"),
    groups = rep(1L, 50), Add = function(method, stratum, code, ...) flags <<- c(flags, code))
  fit <- Without(ScidrAnomalyMissingness, "rpart")(setup, df_Data, df_Data,
    ScidrAnomalyMissingnessArgs(list()))
  expect_true("missingness_model_unavailable" %in% flags)
  expect_true("missingness_unexplained" %in% flags)
  expect_equal(nrow(fit$Cells), 0L)
  df_Block <- data.frame(x = 1:50, y = 1:50, z = 1:50)
  df_Block[2:21, ] <- NA
  df_Block$x[1] <- NA
  setup$variables <- names(df_Block)
  setup$labels <- c(x = "Test", y = "Measure", z = "Value")
  block <- Without(ScidrAnomalyMissingness, "rpart")(setup, df_Block, df_Block,
    ScidrAnomalyMissingnessArgs(list()))
  expect_equal(which(block$Results$Flag), 1L)
  expect_error(Without(ScidrFitPenalizedOrdinal, "ordinalNet")(outcome = "severity"), "ordinalNet")
  expect_error(Without(Mediation_AnalyzeFeatures, "mediation")(), "optional mediation")
  expect_error(Without(Mediation_AnalyzeJointFeatures, "medflex")(), "optional medflex")
})

test_that("empty validation results retain coverage without spurious warnings", {
  df_Data <- data.frame(id = rep(1:10, each = 2), y = rep(0:1, 10), x = 2)
  fit <- suppressWarnings(Biomarker_EvaluatePerformance(df_Data, "y", "x", id_var = "id", verbose = FALSE))
  screen <- suppressWarnings(Biomarker_ScreenPerformance(df_Data, "y", "x", id_var = "id"))
  for (object in list(fit, screen)) {
    expect_silent(review <- object$Diagnostics)
    expect_equal(review$Overview$Participants, 10)
    expect_equal(review$Overview$InputRows, 20)
    expect_equal(review$ExcludedRows, 1:20)
    expect_gt(nrow(review$Failures), 0)
  }
})
