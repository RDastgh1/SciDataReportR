test_that("soft and hard certainty use the correct probabilities and keep node sizes", {
  for (assignment in c("soft", "hard")) {
    model <- ProjectionTestModel(assignment)
    result <- suppressWarnings(suppressMessages(ProjectCluster(model, EmbeddedTestData("Projection"))))
    df_Individual <- result$ProjectionFit$individual
    expected <- if (assignment == "soft") apply(as.matrix(df_Individual[, grep("^SoftProb_", names(df_Individual)), drop = FALSE]), 1, max) else df_Individual$max_prob
    expect_equal(df_Individual$MembershipProbability, expected)
    expect_equal(df_Individual$NodeN, model$ProbFit$node$NodeN[df_Individual$SOM_Node])
    expect_equal(result$DataWithClusters$Flag_OnePersonNode, df_Individual$NodeN == 1)
    expect_identical(levels(df_Individual$FitClass), .SOMFitClassLevels)
    expect_false(result$NoveltyGroups$overall_excess$Excess)
    expect_false(any(result$NoveltyGroups$groups$Candidate))
  }
})

test_that("legacy LOO recovery and explicit training references work", {
  model <- ProjectionTestModel()
  reference <- suppressWarnings(suppressMessages(ProjectCluster(model, EmbeddedTestData("Projection"), distance_reference = "loo")))
  legacy <- model
  legacy$ProbFit$individual$SOM_Distance_CrossFit <- NULL
  legacy$ProbFit$individual$SOM_Distance_LOO <- NULL
  recovered <- suppressWarnings(suppressMessages(ProjectCluster(legacy, EmbeddedTestData("Projection"))))
  expect_equal(recovered$ProjectionFit$individual$NoveltyP,
    reference$ProjectionFit$individual$NoveltyP)
  legacy$ZScoreObject$ZScores <- NULL
  legacy$DataWithClusters <- NULL
  legacy$ModelInfo_SOM$som_model$data <- NULL
  expect_message(suppressWarnings(ProjectCluster(legacy, EmbeddedTestData("Projection"))), "cannot be recovered")
  training <- suppressWarnings(suppressMessages(ProjectCluster(model, EmbeddedTestData("Projection"),
    distance_reference = "training")))
  df_Individual <- training$ProjectionFit$individual
  expect_equal(df_Individual$NoveltyP,
    .SOMConformalP(df_Individual$SOM_Distance, model$ProbFit$individual$SOM_Distance_Training))
})

test_that("same-population unusual rates are closer to chance with LOO", {
  model <- ProjectionTestModel()
  set.seed(902)
  df_Test <- EmbeddedTestData("Projection")
  rates <- vapply(c("training", "loo"), function(reference) {
    projected <- suppressWarnings(suppressMessages(ProjectCluster(model, df_Test, distance_reference = reference)))
    mean(projected$ProjectionFit$individual$Flag_Unusual)
  }, numeric(1))
  expect_lt(abs(rates[["loo"]] - .05), abs(rates[["training"]] - .05))
})


test_that("cross-fitting is reproducible, row aligned and preserves random state", {
  skip_if_not_installed("kohonen")
  zmat <- scale(as.matrix(EmbeddedTestData()))
  grid <- kohonen::somgrid(3, 3, topo = "hexagonal")
  set.seed(417)
  before <- .Random.seed
  reference <- .SOMCrossFit(zmat, grid, 10L, 5L, 23L, colnames(zmat), seq_len(nrow(zmat)))
  expect_identical(.Random.seed, before)
  expect_equal(reference$distance, sqrt(rowSums(reference$residuals$residual^2)))
  expect_lte(diff(range(tabulate(reference$fold))), 1)
  expect_identical(reference, .SOMCrossFit(zmat, grid, 10L, 5L, 23L, colnames(zmat), seq_len(nrow(zmat))))
  expect_error(.SOMCrossFit(zmat, grid, 10L, nrow(zmat) + 1L, 23L,
    colnames(zmat), seq_len(nrow(zmat))), "crossfit_folds")
  rm(".Random.seed", envir = globalenv())
  invisible(.SOMCrossFit(zmat, grid, 10L, 5L, 23L, colnames(zmat), seq_len(nrow(zmat))))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("distance selection controls summaries, percentiles and residual drift", {
  model <- ProjectionTestModel()
  for (reference in c("crossfit", "loo", "training")) {
    result <- suppressWarnings(suppressMessages(ProjectCluster(model,
      EmbeddedTestData("Projection"), distance_reference = reference)))
    distance_column <- switch(reference, crossfit = "SOM_Distance_CrossFit",
      loo = "SOM_Distance_LOO", training = "SOM_Distance_Training")
    distance <- model$ProbFit$individual[[distance_column]]
    individual <- result$ProjectionFit$individual
    expect_equal(individual$NoveltyP, .SOMConformalP(individual$SOM_Distance, distance))
    expect_equal(individual$SOMDist_z_overall,
      (individual$SOM_Distance - mean(distance)) / stats::sd(distance))
    expect_equal(individual$SOMDist_percentile_train,
      vapply(individual$SOM_Distance, function(x) mean(distance <= x), numeric(1)))
    expect_true("median_sq_residual_ratio" %in% names(result$ProjectionFit$variable_drift))
    expect_match(result$ProjectionFit$policy$residual_reference,
      if (reference == "crossfit") "cross-fitted" else "training residuals")
  }
  legacy <- model
  legacy$ProbFit$individual$SOM_Distance_CrossFit <- NULL
  expect_message(suppressWarnings(ProjectCluster(legacy, EmbeddedTestData("Projection"))),
    "Cross-fitted training distances are unavailable")
})

test_that("cross-fitting leaves maps, assignments and soft probabilities identical", {
  df_Training <- EmbeddedTestData()
  args <- list(data = df_Training, variables = names(df_Training),
    method = "finalize", final_model = 1, final_k = 4, som_xdim = 5, som_ydim = 5,
    Relabel = FALSE, mixture_bootstrap_n = 0)
  calibrated <- suppressMessages(suppressWarnings(do.call(CreateClusterModel_SOM_MClust, args)))
  uncalibrated <- suppressMessages(suppressWarnings(do.call(CreateClusterModel_SOM_MClust,
    c(args, list(.compute_crossfit = FALSE)))))
  expect_identical(calibrated$ModelInfo_SOM$som_codes, uncalibrated$ModelInfo_SOM$som_codes)
  columns <- c("Cluster", "Cluster_Hard", "Cluster_Soft",
    grep("^SoftProb_", names(calibrated$ProbFit$individual), value = TRUE))
  expect_identical(calibrated$ProbFit$individual[, columns], uncalibrated$ProbFit$individual[, columns])
  expect_null(uncalibrated$ModelInfo_SOM$ProjectionReference$crossfit)
})

test_that("cross-fitted distances improve repeated no-shift calibration", {
  df_All <- rbind(EmbeddedTestData(), EmbeddedTestData("Projection"))
  results <- lapply(seq_len(3L), function(i) {
    rows <- .WithClusterSeed(6100L + i, sample.int(nrow(df_All), 320L))
    model <- suppressMessages(suppressWarnings(CreateClusterModel_SOM_MClust(
      df_All[rows, ], names(df_All), method = "finalize", final_model = 1,
      final_k = 4, som_xdim = 5, som_ydim = 5, Relabel = FALSE)))
    vapply(c("crossfit", "loo"), function(reference) {
      result <- suppressMessages(suppressWarnings(ProjectCluster(model,
        df_All[-rows, ], distance_reference = reference)))
      c(p = result$ProjectionFit$cohort_shift$P[1],
        effect = result$ProjectionFit$cohort_shift$Statistic[1])
    }, numeric(2))
  })
  crossfit <- vapply(results, function(x) x[, "crossfit"], numeric(2))
  loo <- vapply(results, function(x) x[, "loo"], numeric(2))
  expect_lt(mean(crossfit["p", ] < .05), mean(loo["p", ] < .05))
  expect_lt(abs(mean(crossfit["effect", ]) - .5), abs(mean(loo["effect", ]) - .5))
})


test_that("occupancy compares two estimated count distributions", {
  model <- ProjectionTestModel()
  result <- suppressMessages(suppressWarnings(ProjectCluster(model, EmbeddedTestData("Projection"))))
  n_nodes <- nrow(model$ModelInfo_SOM$som_codes)
  training_counts <- tabulate(model$ProbFit$individual$SOM_Node, n_nodes)
  projected_counts <- tabulate(result$ProjectionFit$individual$SOM_Node, n_nodes)
  keep <- training_counts + projected_counts > 0L
  expected <- .WithClusterSeed(7L, suppressWarnings(stats::chisq.test(
    rbind(training_counts[keep], projected_counts[keep]), simulate.p.value = TRUE, B = 99L)))
  set.seed(17)
  before <- .Random.seed
  actual <- .SOMOccupancyTest(training_counts, projected_counts, B = 99L, seed = 7L)
  expect_identical(.Random.seed, before)
  expect_equal(actual$statistic, unname(expected$statistic))
  expect_equal(actual$p, unname(expected$p.value))
  expect_equal(actual, .SOMOccupancyTest(c(training_counts, 0L),
    c(projected_counts, 0L), B = 99L, seed = 7L))
  expect_equal(.SOMOccupancyTest(sum(training_counts), sum(projected_counts))$p, 1)
  shift <- result$ProjectionFit$cohort_shift
  expect_equal(shift$EffectSize[1:2], shift$Statistic[1:2])
  expect_true(all(shift$EffectSize[4:5] >= 0 & shift$EffectSize[4:5] <= 1))
  expect_true(all(is.finite(shift$NoShiftLow[1:2])))
  expect_true(all(shift$NoShiftLow[1:2] <= shift$NoShiftHigh[1:2]))
  expect_match(shift$Question[5], "approximate")
  expect_match(result$ProjectionFit$cohort_verdict, "^Distance effect")
  benchmark <- model$ModelInfo_SOM$ProjectionReference$crossfit$no_shift_benchmark
  expect_equal(nrow(benchmark), 5L)
  expect_equal(benchmark$N + benchmark$ReferenceN, rep(nrow(model$ProbFit$individual), 5L))
})
