NativeCrossFitInputs <- function() {
  SciDataReportR:::.WithClusterSeed(5321L, {
    Make <- function(n) {
      group <- sample(c(-1, 1), n, replace = TRUE)
      x <- matrix(rnorm(n * 6L), n, 6L)
      x[, 2:6] <- x[, 2:6] + 2.5 * group
      data <- as.data.frame(x)
      names(data) <- paste0("Measure", 1:6)
      data
    }
    training <- Make(400L)
    projection <- Make(200L)
    shifted <- projection
    shifted$Measure1 <- shifted$Measure1 + 3 * sd(training$Measure1)
    Categorise <- function(data) {
      result <- as.data.frame(lapply(seq_along(data), function(j) factor(cut(data[[j]],
        breaks = c(-Inf, -1.5, 0, 1.5, Inf), labels = c("low", "lower middle", "upper middle", "high")),
        levels = c("low", "lower middle", "upper middle", "high"))))
      names(result) <- paste0("Item", seq_along(data))
      result
    }
    list(numeric = list(training = training, projection = projection, shifted = shifted),
      categorical = list(training = Categorise(training), projection = Categorise(projection), shifted = Categorise(shifted)))
  })
}
NativeCrossFitArgs <- function(pipeline, data) {
  args <- list(data = data, variables = names(data), method = "finalize", seed = 23492L)
  if (pipeline == "HDBSCAN") {
    args$final_minPts <- 4L
    args$final_cluster_selection_epsilon <- 0
  } else args$final_k <- 2L
  if (grepl("MClust", pipeline)) args$final_model <- 1L
  if (grepl("PCA_|MCA_", pipeline)) args$components <- 2L
  if (pipeline == "LatentClass") args$nrep <- 2L
  args
}

.NativeCrossFitModels <- new.env(parent = emptyenv())
NativeCrossFitModel <- function(pipeline) {
  if (is.null(.NativeCrossFitModels[[pipeline]])) {
    input <- NativeCrossFitInputs()[[if (pipeline %in% c("MCA_MClust", "LatentClass")) "categorical" else "numeric"]]
    .NativeCrossFitModels[[pipeline]] <- suppressWarnings(suppressMessages(do.call(
      get(paste0("CreateClusterModel_", pipeline)), NativeCrossFitArgs(pipeline, input$training))))
  }
  .NativeCrossFitModels[[pipeline]]
}

NativeCrossFitPipelines <- c("MClust", "KMeans", "Hierarchical", "HDBSCAN", "PCA_MClust", "PCA_KMeans", "Gower_PAM", "LatentClass", "MCA_MClust")

test_that("all native pipelines calibrate held-out scores and share the distance rules", {
  inputs <- NativeCrossFitInputs()
  rates <- list()
  for (pipeline in NativeCrossFitPipelines) {
    input <- inputs[[if (pipeline %in% c("MCA_MClust", "LatentClass")) "categorical" else "numeric"]]
    model <- NativeCrossFitModel(pipeline)
    slot <- SciDataReportR:::.ClusterNativeInfo(model)
    reference <- model[[slot]]$ProjectionReference$crossfit
    expect_equal(nrow(reference), 400L)
    expect_true(all(is.finite(reference$Score)))
    expect_lte(diff(range(table(reference$Fold))), 1L)
    expect_equal(model$DataWithClusters$NoveltyP, SciDataReportR:::.SOMTrainingConformalP(reference$Score))
    expect_lte(mean(model$DataWithClusters$DistanceFit != "Typical"), .0125)
    expect_gte(mean(model$DataWithClusters$DistanceFit != "Typical"), 0)
    projected <- suppressWarnings(suppressMessages(Cluster_Project(model, input$projection)))
    shifted <- suppressWarnings(suppressMessages(Cluster_Project(model, input$shifted)))
    people <- projected$DataWithClusters
    score <- SciDataReportR:::.NativeCrossFitScores(model, people, model[[slot]]$ProjectionReference$score_moments)
    expect_equal(people$NoveltyP, SciDataReportR:::.SOMConformalP(score, reference$Score))
    expect_lte(mean(people$DistanceFit != "Typical"), .04)
    expect_true(all(is.finite(people$NoveltyP)))
    expect_lt(median(shifted$DataWithClusters$NoveltyP), median(people$NoveltyP))
    expect_false(any(people$Flag_NewGroupMember))
    expect_false(anyNA(people$FitClass))
    if ("Flag_BoundaryParticipant" %in% names(people)) expect_identical(people$Membership == "Uncertain", people$Flag_BoundaryParticipant)
    expect_identical(people$FitClass == "Good fit", people$DistanceFit == "Typical" & people$Membership != "Uncertain")
    old <- SciDataReportR:::.NativeNoveltyScreen(model, people)
    expect_identical(people$NoveltyP_InSample, old$p)
    alone <- suppressWarnings(suppressMessages(Cluster_Project(model, input$projection[1, , drop = FALSE])))
    expect_identical(alone$DataWithClusters$NoveltyP, people$NoveltyP[1])
    empty <- suppressWarnings(suppressMessages(Cluster_Project(model, input$projection[FALSE, ])))
    expect_equal(nrow(empty$DataWithClusters), 0L)
    expect_equal(empty$ProjectionFit$fit_table$Total[5], 0L)
    missing <- input$projection[1, , drop = FALSE]
    missing[] <- NA
    unmapped <- suppressWarnings(suppressMessages(Cluster_Project(model, missing)))
    expect_true(is.na(unmapped$DataWithClusters$NoveltyP))
    expect_identical(as.character(unmapped$DataWithClusters$FitClass), "Not mapped (incomplete data)")
    rates[[pipeline]] <- data.frame(Pipeline = pipeline,
      TrainingTail = mean(model$DataWithClusters$DistanceFit != "Typical"),
      NoShiftTail = mean(people$DistanceFit != "Typical"), NoShiftOutlier = mean(people$Flag_Outlier),
      ShiftTail = mean(shifted$DataWithClusters$DistanceFit != "Typical"), ShiftOutlier = mean(shifted$DataWithClusters$Flag_Outlier))
  }
  cat("\nNative cross-fit unit-test rates (proportions):\n")
  print(do.call(rbind, rates), row.names = FALSE)
})

test_that("cross-fitting preserves main fits and reproduces scores without consuming RNG", {
  input <- NativeCrossFitInputs()$numeric
  args <- NativeCrossFitArgs("MClust", input$training)
  model <- NativeCrossFitModel("MClust")
  raw <- suppressWarnings(suppressMessages(SciDataReportR:::.WithoutNativeCalibration(do.call(CreateClusterModel_MClust, args))))
  columns <- c("Cluster", "MembershipProbability", "Entropy", "Margin", "Flag_BoundaryParticipant", grep("^Prob_", names(model$DataWithClusters), value = TRUE))
  expect_identical(model$DataWithClusters[, columns], raw$DataWithClusters[, columns])
  set.seed(543L)
  before <- .Random.seed
  again <- suppressWarnings(suppressMessages(do.call(CreateClusterModel_MClust, args)))
  # The calibration phase itself, unlike existing full-model fitting, has an isolated stream.
  expected <- .Random.seed
  calibration <- suppressWarnings(suppressMessages(SciDataReportR:::.NativeCrossFit(raw,
    SciDataReportR:::.CreateClusterModel_MClust,
    list(data = input$training, variables = names(input$training), method = "finalize", final_k = 2L, final_model = 1L, seed = 23492L),
    seed = 23494L)))
  expect_identical(.Random.seed, expected)
  expect_identical(again$ModelInfo_MClust$ProjectionReference, model$ModelInfo_MClust$ProjectionReference)
  expect_identical(calibration$ModelInfo_MClust$ProjectionReference, model$ModelInfo_MClust$ProjectionReference)
  expect_error(Cluster_Project(raw, input$projection), "refit")
  expect_error(CreateClusterModel_KMeans(input$training, names(input$training), method = "finalize", final_k = 2L, crossfit_folds = 1L), "crossfit_folds")
  expect_error(Cluster_Project(model, input$projection, high_distance_quantile = .95), "unusual_alpha/outlier_alpha")
})

test_that("same-k covariance fallback is recorded without changing the full model", {
  input <- NativeCrossFitInputs()$numeric$training[1:80, ]
  raw <- suppressWarnings(suppressMessages(SciDataReportR:::.WithoutNativeCalibration(
    CreateClusterModel_MClust(input, names(input), method = "finalize", final_k = 2L, final_model = 6L))))
  FailRich <- function(data, variables, method, final_k, final_model, seed,
      stability_resamples = 0L, stability_progress = FALSE, stability_cores = 1L) {
    if (final_model == 6L) stop("forced rich covariance failure")
    SciDataReportR:::.CreateClusterModel_MClust(data, variables, method = method,
      final_k = final_k, final_model = final_model, seed = seed, stability_resamples = 0L)
  }
  expect_message(result <- suppressWarnings(SciDataReportR:::.NativeCrossFit(raw, FailRich,
    list(method = "finalize", final_k = 2L, final_model = 6L, seed = 23492L), folds = 2L, seed = 23494L)),
    "simpler same-k covariance models")
  fold <- result$Specification$crossfit$fold_settings
  expect_identical(fold$RequestedModel, c(6L, 6L))
  expect_identical(fold$ActualModel, c(3L, 3L))
  expect_true(all(grepl("forced rich covariance failure", fold$Failures)))
  expect_identical(result$Specification$selected$k, raw$Specification$selected$k)
  expect_identical(result$ModelInfo_MClust$mclust_model, raw$ModelInfo_MClust$mclust_model)
  NeverFits <- FailRich
  body(NeverFits) <- quote(stop("forced terminal failure"))
  expect_error(SciDataReportR:::.NativeCrossFit(raw, NeverFits,
    list(method = "finalize", final_k = 2L, final_model = 6L, seed = 23492L), folds = 2L), "fold 1.*forced terminal failure")
})

test_that("calibration is once per returned model, not per candidate or stability refit", {
  input <- NativeCrossFitInputs()$numeric$training[1:80, ]
  original <- SciDataReportR:::.NativeCrossFit
  calls <- 0L
  testthat::local_mocked_bindings(.NativeCrossFit = function(...) {
    calls <<- calls + 1L
    original(...)
  }, .package = "SciDataReportR")
  model <- suppressWarnings(suppressMessages(CreateClusterModel_KMeans(input, names(input),
    k_range = 2:3, stability_resamples = 2L, stability_cores = 1L, crossfit_folds = 2L)))
  expect_identical(calls, 1L)
  expect_equal(sum(is.finite(model$ModelInfo_KMeans$ProjectionReference$crossfit$Score)), 80L)
  invisible(suppressWarnings(SciDataReportR:::.WithoutNativeCalibration(CreateClusterModel_KMeans(input,
    names(input), method = "finalize", final_k = 2L))))
  expect_identical(calls, 1L)
})

test_that("joint fit tables balance and summaries retain only the combined questions", {
  people <- data.frame(Cluster = c(1L, 1L, 1L, NA_integer_),
    DistanceFit = factor(c("Typical", "Unusual", "Outlier", NA), levels = c("Typical", "Unusual", "Outlier")),
    Membership = factor(c("Clear", "Uncertain", "Not assessed", NA), levels = c("Clear", "Uncertain", "Not assessed")))
  table <- SciDataReportR:::.ClusterPersonFitTable(people)
  expect_identical(table$DistanceFit, c("Typical", "Unusual", "Outlier", "Not mapped", "Total"))
  expect_named(table, c("DistanceFit", "Clear", "Uncertain", "Not assessed", "Total"))
  expect_identical(table$Total, c(1L, 1L, 1L, 1L, 4L))
  expect_identical(table$`Not assessed`, c(0L, 0L, 1L, 1L, 2L))
  expect_equal(as.integer(colSums(as.matrix(table[1:4, -1]))), as.integer(table[5, -1]))
  expect_true(all(vapply(table[-1], is.integer, logical(1))))
  people$FitClass <- SciDataReportR:::.ClusterFitClass(c("Good fit", "Unusual profile", "Outlier", "Not mapped (incomplete data)"))
  people$Flag_BoundaryParticipant <- c(FALSE, TRUE, FALSE, NA)
  people$Flag_BeyondTraining <- c(FALSE, FALSE, TRUE, NA)
  object <- list(DataWithClusters = people, Specification = list(projection = list(distance_fit = list(outlier_cutoff = .001))))
  snapshot <- SciDataReportR:::.ClusterProjectionSnapshot(object, data.frame(SOM_Distance_CrossFit = 1:300))
  expect_false(any(snapshot$Metric %in% c("Boundary", "FitClass: Outlier", "FitClass: Unusual profile", "FitClass: Uncertain membership", "Beyond training")))
  object$Specification$projection$distance_fit$outlier_cutoff <- .01
  snapshot <- SciDataReportR:::.ClusterProjectionSnapshot(object, data.frame(SOM_Distance_CrossFit = 1:300))
  expect_true("Beyond training" %in% snapshot$Metric)
  expect_match(snapshot$Note[snapshot$Metric == "Beyond training"], "other upper-tail scores")
})

test_that("MCA calibration handles fitted missing modalities without altering assignments", {
  df_Training <- NativeCrossFitInputs()$categorical$training
  df_Training$Item1[seq(1L, 400L, by = 10L)] <- NA
  args <- NativeCrossFitArgs("MCA_MClust", df_Training)
  raw <- suppressWarnings(suppressMessages(SciDataReportR:::.WithoutNativeCalibration(
    do.call(CreateClusterModel_MCA_MClust, args))))
  fitted <- suppressWarnings(suppressMessages(do.call(CreateClusterModel_MCA_MClust, args)))
  expect_identical(fitted$DataWithClusters$Cluster, raw$DataWithClusters$Cluster)
  expect_true(all(is.finite(fitted$DataWithClusters$NoveltyP)))
  expect_true(all(is.finite(fitted$ModelInfo_MClust$ProjectionReference$crossfit$Score)))
  expect_false(anyNA(fitted$DataWithClusters$FitClass))
})
