test_that("all default exports pass the audit without changing fitted models", {
  for (pipeline in MaskedTestPipelines) {
    model <- MaskedTestModel(pipeline)
    before <- serialize(model, NULL)
    set.seed(193L)
    rng <- .Random.seed
    shared <- suppressMessages(suppressWarnings(Cluster_CreateShareableModel(model)))
    expect_identical(.Random.seed, rng, info = pipeline)
    expect_identical(serialize(model, NULL), before, info = pipeline)
    expect_true(shared$Specification$sharing$audit$passed, info = pipeline)
    expect_silent(.ClusterExportAudit(shared, model))
    CheckNoTrainingRows(shared, nrow(model$DataWithClusters))
    expect_null(shared$FoldScorers)
    expect_error(Cluster_CreateShareableModel(shared), "original full model")
    projection <- MaskedTestProject(shared, MaskedTestInputs(pipeline, "Projection")[-1L])
    expect_identical(projection$Specification$projection$calibration_source, "synthetic")
  }
})

test_that("rounded embedded data export safely and planted profiles remain detectable", {
  for (pipeline in MaskedTestPipelines) {
    model <- MaskedTestModel(pipeline, rounded = TRUE)
    shared <- suppressMessages(suppressWarnings(Cluster_CreateShareableModel(model)))
    expect_true(shared$Specification$sharing$audit$passed, info = pipeline)
    expect_silent(.ClusterExportAudit(shared, model))
    parameters <- .ClusterProjectionParameters(model)
    vars_Numeric <- parameters$variables[vapply(model$DataWithClusters[, parameters$variables, drop = FALSE], is.numeric, logical(1))]
    if (length(vars_Numeric)) {
      planted <- shared
      planted$extra <- list(profile = unname(as.numeric(model$DataWithClusters[1L, vars_Numeric])))
      expect_error(.ClusterExportAudit(planted, model), "extra.*profile", info = pipeline)
    } else {
      # Categorical labels are exempt, but row-aligned individual category data
      # still fail the independent training-size guard.
      planted <- shared
      planted$extra <- model$DataWithClusters[, model$vars_used, drop = FALSE]
      expect_error(.ClusterExportAudit(planted, model), "training-sized", info = pipeline)
    }
  }
})

test_that("the guard distinguishes profiles, rare values and common single values", {
  model <- MaskedTestModel("KMeans", rounded = TRUE)
  parameters <- .ClusterProjectionParameters(model)
  shared <- suppressMessages(suppressWarnings(Cluster_CreateShareableModel(model)))
  x <- as.matrix(model$DataWithClusters[, parameters$variables])
  planted <- shared
  planted$extra <- list(profile = x[1L, c(1L, 3L)])
  expect_error(.ClusterExportAudit(planted, model), "profile")
  expect_warning(.ClusterExportAudit(planted, model, TRUE), "profile")
  planted$extra <- list(profile = unname(x[1L, c(1L, 3L)]))
  expect_error(.ClusterExportAudit(planted, model), "partial vector")
  planted$extra <- list(frame = as.data.frame(t(x[1L, ])))
  expect_error(.ClusterExportAudit(planted, model), "extra.*frame")
  frequencies <- table(x[, 1L])
  common <- as.numeric(names(frequencies)[frequencies > 1L & !names(frequencies) %in% c("0", "1")])[1L]
  planted$extra <- list(value = common)
  expect_silent(.ClusterExportAudit(planted, model))
  unique <- as.numeric(names(frequencies)[frequencies == 1L])
  rare <- unique[vapply(unique, function(value) .ClusterExportRareMatch(value, .ClusterExportTraining(parameters, model$DataWithClusters)), logical(1))][1L]
  expect_true(is.finite(rare))
  planted$extra <- list(value = rare)
  expect_error(.ClusterExportAudit(planted, model), "single value unique")
  planted$extra <- list(values = rep(0, nrow(model$DataWithClusters)))
  expect_error(.ClusterExportAudit(planted, model), "training-sized")
})

test_that("HDBSCAN and medoid exemplars are pooled and recalibrated", {
  for (pipeline in c("HDBSCAN", "Hierarchical", "Gower_PAM")) {
    model <- MaskedTestModel(pipeline)
    shared <- suppressMessages(suppressWarnings(Cluster_CreateShareableModel(model, prepare_masks = list(model$vars_used[1L]))))
    parameters <- shared$ProjectionParameters
    expect_true(all(parameters$exemplar_n >= 5L), info = pipeline)
    expect_true(all(vapply(shared$MaskedProjectionCache, function(x) is.null(x$fold_models), logical(1))))
    expect_false(identical(shared$ProjectionReference$reference, .ClusterBaseReference(model)$reference), info = pipeline)
    if (pipeline == "HDBSCAN") {
      expect_lte(nrow(parameters$cores), floor(nrow(model$DataWithClusters) / 5) + length(unique(parameters$core_clusters)))
      data <- MaskedTestInputs(pipeline, "Projection")
      full <- MaskedTestProject(model, data)$DataWithClusters$Cluster
      exported <- MaskedTestProject(shared, data)$DataWithClusters$Cluster
      expect_gte(mean(exported == full), .9)
      expect_gte(mclust::adjustedRandIndex(exported, full), .9)
    } else {
      expect_warning(kept <- suppressMessages(Cluster_CreateShareableModel(model, medoids = "keep")), "exact individual medoid")
      expect_identical(kept$ProjectionParameters$medoids, .ClusterProjectionParameters(model)$medoids)
      expect_silent(.ClusterExportAudit(kept, model, medoids = "keep"))
    }
    for (cohort in c("training", "synthetic")) {
      summary <- shared$Specification$sharing$sensitivity[[cohort]]$summary
      expect_true(summary$MeanARI >= 0 && summary$MeanARI <= 1)
      expect_true(all(is.finite(unlist(summary[c("NoveltyShiftMedian", "NoveltyShiftP95", "NoveltyShiftMax", "CommonNoveltyShiftMedian", "CommonNoveltyShiftP95", "CommonNoveltyShiftMax")]))))
    }
    sweep <- suppressMessages(suppressWarnings(.Cluster_ShareSensitivity(model, c(3L, 5L))))
    expect_identical(sweep$SparseMin, c(3L, 5L))
  }
})

test_that("pooled HDBSCAN groups form a partition and rare labels borrow safely", {
  model <- MaskedTestModel("HDBSCAN")
  parameters <- .ClusterProjectionParameters(model)
  rows <- model$DataWithClusters
  pooled <- .ClusterExportPoolParameters(parameters, rows, 5L, 123L)
  members <- unlist(pooled$groups)
  expect_false(anyDuplicated(members) > 0L)
  expect_setequal(members, which(.ClusterExportCoreLabels(parameters, rows) > 0L))
  altered <- parameters
  altered$core_clusters[1L] <- 99L
  expect_warning(rare <- .ClusterExportPoolParameters(altered, rows, 5L, 123L), "borrows distinct people")
  expect_true(99L %in% rare$parameters$core_clusters)
  expect_true(all(rare$parameters$exemplar_n >= 5L))
  expect_true(all(vapply(rare$groups, function(x) !anyDuplicated(x), logical(1))))
  tiny <- parameters
  tiny$cores <- tiny$cores[1:3, , drop = FALSE]
  tiny$core_clusters <- rep(1L, 3L)
  expect_error(.ClusterExportPoolParameters(tiny, rows, 5L, 123L), "SOM_HDBSCAN")
})

test_that("mixed Gower modes and pooled SOM range consumers remain usable", {
  df_Training <- EmbeddedTestData("Training", c("Var1", "Var2", "CatVar1", "CatVar2"))
  df_Training$Binary <- df_Training$CatVar1 == levels(df_Training$CatVar1)[1L]
  model <- suppressMessages(suppressWarnings(CreateClusterModel_Gower_PAM(df_Training,
    names(df_Training), method = "finalize", final_k = 4L)))
  shared <- suppressMessages(suppressWarnings(Cluster_CreateShareableModel(model)))
  expect_true(is.factor(shared$ProjectionParameters$medoids$CatVar1))
  expect_true(is.logical(shared$ProjectionParameters$medoids$Binary))
  expect_true(all(shared$ProjectionParameters$exemplar_n >= 5L))
  expect_silent(.ClusterExportAudit(shared, model))
  som <- MaskedTestModel("SOM_MClust")
  exported <- suppressMessages(suppressWarnings(Cluster_CreateShareableModel(som)))
  ranges <- exported$ProjectionReference$variable_ranges
  expect_true(all(ranges$PoolMinN >= 5L))
  actual <- .ClusterRanges(.ClusterProjectionParameters(som), som$DataWithClusters)
  expect_true(all(ranges$Minimum >= actual$Minimum))
  expect_true(all(ranges$Maximum <= actual$Maximum))
  result <- .ClusterProjectionRanges(exported, exported$ProjectionParameters,
    MaskedTestInputs("SOM_MClust", "Projection"))
  expect_length(result$outside, nrow(MaskedTestInputs("SOM_MClust", "Projection")))
})

test_that("two-coordinate tolerance and metadata boundaries are explicit", {
  model <- MaskedTestModel("KMeans", rounded = TRUE)
  shared <- suppressMessages(suppressWarnings(Cluster_CreateShareableModel(model)))
  parameters <- .ClusterProjectionParameters(model)
  x <- as.matrix(model$DataWithClusters[, parameters$variables])
  frequencies <- table(x[, 1L])
  common <- as.numeric(names(frequencies)[frequencies > 1L])[1L]
  person <- which(x[, 1L] == common)[1L]
  value <- stats::setNames(rep(98765, ncol(x)), colnames(x))
  value[1L] <- common
  planted <- shared
  planted$extra <- list(value = value)
  expect_silent(.ClusterExportAudit(planted, model))
  value[1:2] <- x[person, 1:2] + .5e-10
  planted$extra$value <- value
  expect_error(.ClusterExportAudit(planted, model), "profile match")
  value[1:2] <- x[person, 1:2] + 2e-10
  planted$extra$value <- value
  expect_silent(.ClusterExportAudit(planted, model))
  planted$extra <- list(N = x[person, ])
  expect_error(.ClusterExportAudit(planted, model), "extra.*N.*profile")
  planted$extra <- list(reference = list(probabilities = x[person, ]))
  expect_error(.ClusterExportAudit(planted, model), "extra.*probabilities.*profile")
  planted$extra <- list(frame = as.data.frame(matrix(x[person, ], nrow = 1L)))
  expect_error(.ClusterExportAudit(planted, model), "extra.*frame.*profile")
  planted <- shared
  attr(planted$ProjectionParameters$clusters, "hidden") <- x[person, ]
  expect_error(.ClusterExportAudit(planted, model), "hidden.*profile")
  training <- .ClusterExportTraining(parameters, model$DataWithClusters)
  expect_true(.ClusterExportProfileMatch(common, training, parameters$variables[1L], "raw"))
})


test_that("Gaussian automatic bandwidth survives export recalibration", {
  model <- ReassignProjectionTestModel(MaskedTestModel("SOM_MClust"), soft_kernel = "gaussian")
  model$Specification$projection$bandwidth_source <- "auto"
  model$Specification$projection$soft_bandwidth <- 1e6
  before <- serialize(model, NULL)
  shared <- suppressMessages(suppressWarnings(Cluster_CreateShareableModel(model)))
  expect_identical(serialize(model, NULL), before)
  bandwidth <- shared$ProjectionParameters$settings$soft_bandwidth
  expect_lt(bandwidth, 1e3)
  expect_gt(bandwidth, 0)
  expect_identical(shared$ProjectionReference$parameters$settings$soft_bandwidth, bandwidth)
  expect_identical(shared$Specification$projection$soft_bandwidth, bandwidth)
  data <- MaskedTestInputs("SOM_MClust", "Projection")
  expect_true(all(is.finite(MaskedTestProject(shared, data)$DataWithClusters$NoveltyP)))
})

test_that("medoid keep exemptions do not cover similarly named injected fields", {
  model <- MaskedTestModel("Hierarchical")
  kept <- suppressMessages(suppressWarnings(Cluster_CreateShareableModel(model, medoids = "keep")))
  profile <- unname(as.numeric(model$DataWithClusters[1L, model$vars_used]))
  kept$extra <- list(medoids = profile)
  expect_error(.ClusterExportAudit(kept, model, medoids = "keep"), "extra.*medoids.*profile")
  kept$extra <- NULL
  attr(kept$ProjectionParameters$medoids, "hidden") <- profile
  expect_error(.ClusterExportAudit(kept, model, medoids = "keep"), "hidden.*profile")
  attr(kept$ProjectionParameters$medoids, "hidden") <- NULL
  attr(kept$ProjectionParameters$clusters, "levels") <- rep("metadata", nrow(model$DataWithClusters))
  expect_error(.ClusterExportAudit(kept, model, medoids = "keep"), "levels.*training-sized")
})

test_that("explicit warning mode permits supported but profile-matching aggregates", {
  df_Training <- MaskedTestInputs("KMeans")
  df_Training$Var1 <- 2
  df_Training$Var2 <- 3
  model <- suppressMessages(suppressWarnings(CreateClusterModel_KMeans(df_Training,
    names(df_Training), method = "finalize", final_k = 4L, Scaling = "None")))
  before <- serialize(model, NULL)
  expect_error(suppressMessages(suppressWarnings(Cluster_CreateShareableModel(model))), "profile|pooled mean")
  expect_warning(shared <- suppressMessages(Cluster_CreateShareableModel(model, allow_individual_values = TRUE)), "privacy scan")
  expect_false(shared$Specification$sharing$audit$passed)
  expect_identical(serialize(model, NULL), before)
  expect_true(all(vapply(shared$ProjectionReference$synthetic$units, `[[`, integer(1), "n") >= 5L))
})


test_that("unrecognized coordinate names cannot hide common-valued profiles", {
  model <- MaskedTestModel("KMeans", rounded = TRUE)
  shared <- suppressMessages(suppressWarnings(Cluster_CreateShareableModel(model)))
  parameters <- .ClusterProjectionParameters(model)
  x <- as.matrix(model$DataWithClusters[, parameters$variables])
  common <- vapply(seq_len(ncol(x)), function(j) {
    frequencies <- table(x[, j])
    as.numeric(frequencies[match(as.character(x[, j]), names(frequencies))]) > 1L
  }, logical(nrow(x)))
  person <- which(rowSums(common) == ncol(x))[1L]
  expect_true(is.finite(person))
  z <- .ClusterObservedMatrix(parameters, model$DataWithClusters, parameters$variables)
  planted <- shared
  planted$extra <- list(profile = stats::setNames(z[person, ], paste0("Z_", parameters$variables)))
  expect_error(.ClusterExportAudit(planted, model), "profile match")
  planted$extra$profile <- stats::setNames(x[person, c(1L, 3L)], c("left", "right"))
  expect_error(.ClusterExportAudit(planted, model), "partial vector")
  planted$extra <- list(profile = matrix(x[person, ], nrow = 1L, dimnames = list(NULL, paste0("renamed_", seq_len(ncol(x))))))
  expect_error(.ClusterExportAudit(planted, model), "profile match")
})


test_that("unknown matrix orientations and arrays cannot hide rounded profiles", {
  model <- MaskedTestModel("KMeans", rounded = TRUE)
  shared <- suppressMessages(suppressWarnings(Cluster_CreateShareableModel(model)))
  parameters <- .ClusterProjectionParameters(model)
  x <- as.matrix(model$DataWithClusters[, parameters$variables])
  common <- vapply(seq_len(ncol(x)), function(j) {
    frequencies <- table(x[, j])
    as.numeric(frequencies[match(as.character(x[, j]), names(frequencies))]) > 1L
  }, logical(nrow(x)))
  person <- which(rowSums(common) == ncol(x))[1L]
  profile <- unname(x[person, ])
  representations <- list(matrix(profile, ncol = 1L), matrix(profile, nrow = 1L),
    array(profile, c(length(profile), 1L, 1L)), array(profile, c(1L, length(profile), 1L)),
    as.data.frame(matrix(profile, ncol = 1L)), as.list(stats::setNames(profile, parameters$variables)))
  for (representation in representations) for (field in c("profile", "mean", "medoids", "codes")) {
    planted <- shared
    planted$extra <- stats::setNames(list(representation), field)
    expect_error(.ClusterExportAudit(planted, model, medoids = "keep"), "profile match")
  }
})

test_that("profile match agrees with the sweep-based comparison", {
  set.seed(12)
  raw <- matrix(rnorm(60), 20, dimnames = list(NULL, c("a", "b", "c")))
  training <- list(raw = raw, z = scale(raw))
  hit <- raw[7, ]
  near <- hit + c(0, 0, 1)
  miss <- hit + 1
  expect_true(.ClusterExportProfileMatch(hit, training, names(hit), "raw"))
  expect_true(.ClusterExportProfileMatch(near, training, names(near), "raw"))
  expect_false(.ClusterExportProfileMatch(miss, training, names(miss), "raw"))
  expect_true(.ClusterExportProfileMatch(hit[c("c", "a")], training, c("c", "a"), "raw"))
})
