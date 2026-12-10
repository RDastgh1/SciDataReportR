test_that("every pipeline names absent columns and supports cohort masking", {
  for (pipeline in MaskedTestPipelines) {
    model <- MaskedTestModel(pipeline)
    df_New <- MaskedTestInputs(pipeline, "Projection")
    variable <- names(df_New)[1L]
    expect_warning(suppressMessages(ProjectCluster(model, df_New[-1L])), variable, fixed = TRUE, info = pipeline)
    expect_message(suppressWarnings(ProjectCluster(model, df_New[-1L], missing_variables = "error")), "deprecated")
    prepared <- suppressWarnings(suppressMessages(PrepareMaskedProjection(model, variable)))
    projected <- MaskedTestProject(prepared, df_New[-1L], missing_variables = "mask")
    expect_identical(projected$Specification$projection$masked_variables, variable, info = pipeline)
    labels <- unique(model$DataWithClusters$Cluster)
    if (grepl("HDBSCAN", pipeline)) labels <- union(labels, 0L)
    expect_true(all(na.omit(projected$DataWithClusters$Cluster) %in% labels), info = pipeline)
    expect_true(projected$ProjectionFit$mask_check$overall$MeanARI >= -1, info = pipeline)
    expect_true(projected$ProjectionFit$mask_check$overall$MeanARI <= 1, info = pipeline)
    expect_true("Flag_UnreliableCluster" %in% names(projected$DataWithClusters))
    if (grepl("^SOM", pipeline)) {
      explanation <- ExplainSOMAssignment(projected, row = 1L)
      expect_identical(explanation$settings$observed_variables, setdiff(model$vars_used, variable))
    }
    df_Missing <- df_New[1:2, -1L, drop = FALSE]
    df_Missing[1L, 1L] <- NA
    missing <- MaskedTestProject(prepared, df_Missing, missing_variables = "mask")
    if (length(model$vars_used) == 3L) {
      expect_true(is.na(missing$DataWithClusters$Cluster[1L]), info = pipeline)
      expect_identical(as.character(missing$DataWithClusters$FitClass[1L]), "Not mapped (incomplete data)")
    } else expect_false(is.na(missing$DataWithClusters$Cluster[1L]), info = pipeline)
    expect_equal(nrow(missing$DataWithClusters), 2L)
  }
})

test_that("Gaussian masking equals the marginal posterior for all covariance models", {
  skip_if_not_installed("mclust")
  df_Training <- EmbeddedTestData(variables = paste0("Var", 1:4))
  x <- scale(as.matrix(df_Training))
  for (name in c("EII", "VII", "EEI", "VEI", "EVI", "VVI", "EEE", "VEE", "EVE", "EEV", "VVE", "VEV", "EVV", "VVV")) {
    fit <- suppressWarnings(eval(bquote(mclust::Mclust(.(x), G = 4L, modelNames = .(name), verbose = FALSE)),
      envir = asNamespace("mclust")))
    expect_false(is.null(fit), info = name)
    parameters <- .ClusterGaussianParameters(fit)
    observed <- c(1L, 3L, 4L)
    person <- x[1L, observed]
    joint <- vapply(seq_len(4L), function(j) {
      covariance <- parameters$sigma[observed, observed, j]
      delta <- person - parameters$mean[observed, j]
      parameters$pro[j] * exp(-.5 * drop(t(delta) %*% solve(covariance, delta))) /
        sqrt((2 * pi)^length(observed) * det(covariance))
    }, numeric(1))
    actual <- .ClusterGaussianScore(matrix(person, nrow = 1L), parameters, observed)$probability[1L, ]
    expect_equal(actual, joint / sum(joint), tolerance = 1e-8, info = name)
    expect_equal(sum(.ClusterGaussianScore(matrix(person[1L], 1L), parameters, observed[1L])$probability), 1)
  }
})

test_that("prepared caches reuse calibration and survive serialization", {
  model <- MaskedTestModel("KMeans")
  prepared <- suppressMessages(PrepareMaskedProjection(model, "Var1"))
  reference <- prepared$MaskedProjectionCache
  expect_message(again <- PrepareMaskedProjection(prepared, "Var1"), NA)
  expect_identical(again$MaskedProjectionCache, reference)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path))
  saveRDS(prepared, path)
  restored <- readRDS(path)
  expect_identical(restored$MaskedProjectionCache, reference)
  df_New <- MaskedTestInputs("KMeans", "Projection")[-1L]
  first <- MaskedTestProject(prepared, df_New, missing_variables = "mask")
  second <- MaskedTestProject(first, df_New, missing_variables = "mask")
  expect_identical(first$DataWithClusters, second$DataWithClusters)
})

test_that("guards and unmasked projection preserve the original reference and RNG", {
  for (pipeline in MaskedTestPipelines) {
    model <- MaskedTestModel(pipeline)
    df_New <- MaskedTestInputs(pipeline, "Projection")
    expect_error(ProjectCluster(model, df_New[FALSE], missing_variables = "mask"), "every training variable")
    expect_warning(PrepareMaskedProjection(model, head(model$vars_used, floor(length(model$vars_used) / 2) + 1L)), "More than half")
    slot <- if (grepl("^SOM", pipeline)) "ModelInfo_SOM" else .ClusterNativeInfo(model)
    before <- model[[slot]]$ProjectionReference
    set.seed(671L)
    rng <- .Random.seed
    plain <- MaskedTestProject(model, df_New)
    after <- .Random.seed
    set.seed(671L)
    empty_mask <- MaskedTestProject(model, df_New, missing_variables = "mask")
    # Runtime is measured per call; every other output must remain identical.
    expect_true(is.finite(plain$Specification$timing$projection_seconds) &&
      plain$Specification$timing$projection_seconds >= 0, info = pipeline)
    expect_true(is.finite(empty_mask$Specification$timing$projection_seconds) &&
      empty_mask$Specification$timing$projection_seconds >= 0, info = pipeline)
    plain$Specification$timing$projection_seconds <- NULL
    empty_mask$Specification$timing$projection_seconds <- NULL
    expect_identical(empty_mask, plain, info = pipeline)
    expect_identical(.Random.seed, after, info = pipeline)
    expect_identical(model[[slot]]$ProjectionReference, before, info = pipeline)
    expect_identical(after, rng, info = pipeline)
  }
})

test_that("redundant SOM markers remain recoverable and novel tails are calibrated", {
  model <- ProjectionTestModel()
  prepared <- suppressMessages(PrepareMaskedProjection(model, "Var1"))
  result <- MaskedTestProject(prepared, EmbeddedTestData("Projection")[-1L],
    missing_variables = "mask", mask_recovery_threshold = .65)
  expect_gt(result$ProjectionFit$mask_check$overall$MeanARI, .7)
  expect_false(any(result$DataWithClusters$Flag_UnreliableCluster, na.rm = TRUE))
  expect_lt(mean(result$DataWithClusters$NoveltyP <= .01, na.rm = TRUE), .05)
  expect_s3_class(PlotMaskRecovery(result), "ggplot")
})

test_that("a defining marker loss flags an unreliable cluster", {
  df_Training <- EmbeddedTestData(variables = c("Var1", "Var2"))
  # Var1 is deliberately made the sole separator; the other marker is constant
  # within an overlapping deterministic sequence, all derived from embedded rows.
  group <- rep(seq_len(4L), length.out = nrow(df_Training))
  df_Training$Var1 <- group * 100 + rank(df_Training$Var1) / nrow(df_Training)
  df_Training$Var2 <- rep(seq_len(20L), length.out = nrow(df_Training))
  df_Training$Var3 <- df_Training$Var2
  model <- suppressMessages(CreateClusterModel_KMeans(df_Training, names(df_Training),
    method = "finalize", final_k = 4L, Scaling = "None"))
  result <- suppressWarnings(suppressMessages(ProjectCluster(model, df_Training[-1L], missing_variables = "mask")))
  expect_true(any(!result$ProjectionFit$mask_check$by_cluster$Recovered))
  expect_true(any(result$DataWithClusters$Flag_UnreliableCluster, na.rm = TRUE))
})

test_that("automatic and explicit Gaussian bandwidth policies are respected", {
  model <- MaskedTestModel("SOM_MClust")
  model$Specification$projection$soft_kernel <- "gaussian"
  model$Specification$projection$soft_bandwidth <- 12
  model$Specification$projection$bandwidth_source <- "auto"
  automatic <- suppressMessages(PrepareMaskedProjection(model, "Var1"))
  cache <- automatic$MaskedProjectionCache[[1L]]
  expect_equal(cache$parameters$settings$soft_bandwidth,
    stats::median(cache$reference$values), tolerance = .02)
  explicit <- PrepareMaskedProjection(model, "Var1", gaussian_bandwidth = "stored")
  expect_equal(explicit$MaskedProjectionCache[[1L]]$parameters$settings$soft_bandwidth, 12)
  model$Specification$projection$bandwidth_source <- NULL
  expect_error(PrepareMaskedProjection(model, "Var1"), "provenance is unknown")
})

test_that("legacy models reconstruct folds only once and retain unmasked results", {
  for (pipeline in MaskedTestPipelines) {
    model <- MaskedTestModel(pipeline)
    legacy <- model
    slot <- if (grepl("^SOM", pipeline)) "ModelInfo_SOM" else .ClusterNativeInfo(model)
    legacy[[slot]]$ProjectionReference$fold_models <- NULL
    legacy[[slot]]$ProjectionReference$fold_arguments <- NULL
    legacy[[slot]]$ProjectionReference$crossfit$codebooks <- NULL
    legacy$Specification$projection$bandwidth_source <- NULL
    df_New <- MaskedTestInputs(pipeline, "Projection")
    expect_identical(MaskedTestProject(legacy, df_New)$DataWithClusters,
      MaskedTestProject(model, df_New)$DataWithClusters)
    prepared <- suppressMessages(suppressWarnings(PrepareMaskedProjection(legacy, model$vars_used[1L])))
    expect_identical(prepared$MaskedProjectionCache[[1L]]$calibration_source, "synthetic")
    expect_message(PrepareMaskedProjection(prepared, model$vars_used[2L]), NA)
    projected <- MaskedTestProject(prepared, df_New[-1L], missing_variables = "mask")
    expect_true(is.finite(projected$ProjectionFit$mask_check$overall$MeanARI))
  }
})

test_that("unmasked centroid ties retain the legacy labels and random stream", {
  parameters <- .ClusterProjectionParameters(MaskedTestModel("KMeans"))
  parameters$scaling <- NULL
  parameters$scaling_type <- "None"
  parameters$centers[1:2, ] <- 0
  parameters$centers[3:4, ] <- 100
  df_New <- MaskedTestInputs("KMeans", "Projection")[1:20, ]
  squared <- vapply(seq_len(nrow(parameters$centers)), function(j)
    rowSums(sweep(as.matrix(df_New), 2L, parameters$centers[j, ], "-")^2), numeric(nrow(df_New)))
  set.seed(902L)
  expected <- max.col(-squared)
  expected_seed <- .Random.seed
  set.seed(902L)
  scored <- .ClusterParameterScore(parameters, df_New)
  expect_identical(scored$cluster, expected)
  expect_identical(.Random.seed, expected_seed)
})
