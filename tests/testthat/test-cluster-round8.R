test_that("exported seed defaults and projection methods use one root seed", {
  constructors <- grep("^CreateClusterModel_", getNamespaceExports("SciDataReportR"), value = TRUE)
  for (name in constructors) expect_identical(formals(get(name))$seed, 23492L, info = name)
  for (name in constructors) {
    method <- getS3method("ProjectCluster", sub("CreateClusterModel_", "Pipeline_", name))
    expect_identical(formals(method)$seed, 23492L)
    # `...` matches the generic; extra arguments still stop
    expect_true("..." %in% names(formals(method)))
  }
  for (name in c("ScreenSOMGrid", "SelectSOMGrid", "ScreenSOMGridStability",
      "CompareClusterMethodStability", "ConfirmClusterMethodStability", "ConfirmSOMGridStability",
      "RefitSOMSensitivity", "CreatePCAObject", "CreateMCAObject", "BuildFeatureWGCNA",
      "DetectDataAnomalies", "DetectLongitudinalAnomalies", "EvaluateBiomarkerPerformance",
      "ScreenBiomarkerPerformance", "MultivariableRegressionTable")) {
    expect_identical(formals(get(name))$seed, 23492L, info = name)
  }
  expect_identical(.ClusterSeeds(23492L, TRUE), list(seed_som = 23492L,
    seed_mixture = 2146666039L, seed_crossfit = 23494L, seed_stability = 23493L))
  expect_equal(.ClusterMixtureControl()$mixture_weighted_starts, 10L)
  expect_error(.ClusterMixtureControl(list(mixture_weighted_start = 2L)), "Unknown")
})

test_that("occupancy weighted mixtures match expanded-data likelihoods", {
  skip_if_not_installed("mclust")
  suppressPackageStartupMessages(library(mclust))
  set.seed(34)
  X <- matrix(rnorm(600), 200, 3)
  X[101:200, ] <- X[101:200, ] + 8
  for (model in 1:3) for (integer_weights in c(FALSE, TRUE)) {
    weights <- if (integer_weights) rep(1:3, length.out = 200) else rep(1, 200)
    expanded <- X[rep(seq_len(nrow(X)), weights), ]
    reference <- mclust::Mclust(expanded, G = 2, modelNames = c("EEI", "VVI", "EEE")[[model]], verbose = FALSE)
    rng <- .Random.seed
    fit <- .FitWeightedSOMMclust(X, weights, 2, model, itmax = 1000L, tol = 1e-10)
    expect_identical(.Random.seed, rng)
    expect_lt(abs(fit$loglik - as.numeric(reference$loglik)), if (integer_weights) 1e-3 else .05)
    expect_gte(mclust::adjustedRandIndex(rep(fit$classification, weights), reference$classification), .99)
  }
  expect_error(.FitWeightedSOMMclust(X, rep(1, 200), 2, 1, starts = 0), "positive integer")
})

test_that("models and projections expose unique tables and a cohort snapshot", {
  df_Training <- EmbeddedTestData()[1:180, ]
  model <- suppressWarnings(suppressMessages(CreateClusterModel_SOM_MClust(df_Training,
    names(df_Training), method = "finalize", final_k = 2, final_model = 1,
    som_xdim = 5, som_ydim = 5, som_epochs = 5, Relabel = FALSE)))
  expect_null(model$ProbFit)
  expect_true(is.list(model$ModelFit))
  expect_null(model$ModelFit$individual)
  expect_null(model$Specification$candidate_grid)
  expect_identical(model$Specification$seed, 23492L)
  expect_identical(model$Specification$seeds$seed_som, 23492L)
  expect_null(model$Specification$preprocessing$SOMTraining$seed)
  model$Specification$stability <- list(seed = 23493L,
    som_training = list(mode = "batch", initialization_seed = 23492L))
  model <- .ClusterCompactModel(model)
  expect_null(model$Specification$stability$seed)
  expect_null(model$Specification$stability$som_training$initialization_seed)
  expect_identical(model$Specification$stability$som_training$mode, "batch")
  expect_error(ProjectCluster(model, df_Training[1, ], benchmark_resample = 5L), "unused argument")
  for (size in 1:2) {
    projected <- suppressMessages(ProjectCluster(model, df_Training[seq_len(size), ], benchmark_resamples = 5L))
    expect_null(projected$ProjectionFit$individual)
    expect_true(all(c("SOM_Node", "SOM_Distance", "NodeCluster", "SOMDist_percentile_train") %in% names(projected$DataWithClusters)))
    snapshot <- projected$ProjectionFit$summary
    expect_identical(names(snapshot), c("Metric", "Value", "N", "OutOf", "Note"))
    expect_identical(snapshot$N[1:3], c(size, size, 0L))
    expect_type(snapshot$Value, "character")
    expect_type(snapshot$N, "integer")
    expect_true(any(grepl("share: training", snapshot$Metric)))
  }
  df_Incomplete <- df_Training[1:2, ]
  df_Incomplete[,] <- NA_real_
  projected <- suppressMessages(ProjectCluster(model, df_Incomplete, benchmark_resamples = 5L))
  expect_equal(projected$ProjectionFit$summary$N[1:3], c(2L, 0L, 2L))
  expect_true(all(is.na(projected$DataWithClusters$NoveltyP)))
})

test_that("renamed ancillary seeds reach resampling and regression helpers", {
  skip_if_not_installed("pROC")
  df_Input <- data.frame(y = sin(seq_len(60)), x = cos(seq_len(60) / 3))
  fit <- suppressWarnings(MultivariableRegressionTable(Data = df_Input,
    OutcomeVars = "y", PredictorVars = "x", Method = "lm", Relabel = FALSE, seed = 17L))
  expect_identical(fit$Metadata$AnalysisSettings$Seed, 17L)
  first <- suppressMessages(EvaluateBiomarkerPerformance(df_Input, "y", "x",
    Validation = "cross_validation", CVFolds = 2, CIBootstrapR = 4, Relabel = FALSE, seed = 17L))
  second <- suppressMessages(EvaluateBiomarkerPerformance(df_Input, "y", "x",
    Validation = "cross_validation", CVFolds = 2, CIBootstrapR = 4, Relabel = FALSE, seed = 17L))
  expect_identical(first$ValidationPredictions, second$ValidationPredictions)
})

test_that("snapshot counts use mapped denominators and rank excess contributions", {
  df_People <- data.frame(Cluster = c(1L, 1L, 2L, NA), SOM_Node = c(1L, 2L, 3L, NA),
    FitClass = factor(c("Good fit", "Outlier", "Good fit", "Not mapped (incomplete data)")),
    Flag_BoundaryParticipant = c(FALSE, TRUE, FALSE, NA),
    Flag_Outlier = c(FALSE, TRUE, FALSE, NA), Flag_Unusual = c(FALSE, TRUE, FALSE, NA),
    Flag_BeyondTraining = c(FALSE, TRUE, FALSE, NA), Flag_NewGroupMember = c(FALSE, FALSE, FALSE, NA),
    NoveltyP = c(.8, .01, .5, NA), SOMDist_percentile_train = c(.2, 1, .5, NA))
  object <- list(DataWithClusters = df_People, ProjectionFit = list(
    groups = list(groups = data.frame(Candidate = c(TRUE, FALSE))), cohort_verdict = "Descriptive verdict",
    variable_drift = data.frame(Variable = c("a", "b", "c"), Label = c("First", "Second", "Third"),
      share_of_excess = c(.1, .6, .3))))
  snapshot <- .ClusterProjectionSnapshot(object, data.frame(Cluster = c(1L, 2L, 2L)))
  expect_identical(snapshot$N[1:3], c(4L, 3L, 1L))
  outlier <- snapshot[snapshot$Metric == "Outliers", ]
  expect_identical(outlier$N, 1L)
  expect_identical(outlier$OutOf, 3L)
  expect_identical(outlier$Value, "33.3%")
  expect_identical(snapshot$N[snapshot$Metric == "Candidate new groups"], 1L)
  expect_identical(snapshot$Value[snapshot$Metric == "Excess residual contribution 1"], "Second: 60.0%")
  expect_identical(snapshot$Value[snapshot$Metric == "Median NoveltyP"], "0.500")
  expect_identical(snapshot$N[grepl("Cluster 1 share", snapshot$Metric)], c(2L, 1L))
  expect_identical(snapshot$OutOf[grepl("Cluster 1 share", snapshot$Metric)], c(3L, 3L))
})
