test_that("soft and hard certainty use the correct probabilities and keep node sizes", {
  for (assignment in c("soft", "hard")) {
    model <- ProjectionTestModel(assignment)
    result <- suppressWarnings(suppressMessages(Cluster_Project(model, EmbeddedTestData("Projection"))))
    df_Individual <- result$DataWithClusters
    expected <- if (assignment == "soft") apply(as.matrix(df_Individual[, grep("^SoftProb_", names(df_Individual)), drop = FALSE]), 1, max) else df_Individual$NodeProbMax
    expect_equal(df_Individual$MembershipProbability, unname(expected))
    expect_equal(df_Individual$NodeN, model$ModelFit$node$NodeN[df_Individual$SOM_Node])
    expect_equal(result$DataWithClusters$Flag_OnePersonNode, df_Individual$NodeN == 1)
    expect_identical(levels(df_Individual$FitClass), .SOMFitClassLevels)
    expect_false(result$ProjectionFit$groups$overall_excess$Excess)
    expect_false(any(result$ProjectionFit$groups$groups$Candidate))
  }
})

test_that("projection requires cross-fitted distances and rejects removed selectors", {
  model <- ProjectionTestModel()
  model$DataWithClusters$SOM_Distance_CrossFit <- NULL
  expect_error(Cluster_Project(model, EmbeddedTestData("Projection")), "refit.*cross-fitting")
  model <- ProjectionTestModel()
  expect_error(Cluster_Project(model, EmbeddedTestData("Projection"), distance_reference = "training"), "unused argument.*distance_reference")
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

test_that("cross-fitting controls summaries, percentiles and residual drift", {
  model <- ProjectionTestModel()
  result <- suppressWarnings(suppressMessages(Cluster_Project(model, EmbeddedTestData("Projection"))))
  distance <- model$DataWithClusters$SOM_Distance_CrossFit
  individual <- result$DataWithClusters
  expect_equal(individual$NoveltyP, .SOMConformalP(individual$SOM_Distance, distance))
  expect_equal(individual$SOMDist_z_overall, (individual$SOM_Distance - mean(distance)) / stats::sd(distance))
  expect_equal(individual$SOMDist_percentile_train, vapply(individual$SOM_Distance, function(x) mean(distance <= x), numeric(1)))
  expect_match(result$ProjectionFit$policy$residual_reference, "cross-fitted")
})

test_that("cross-fitting leaves maps, assignments and soft probabilities identical", {
  df_Training <- EmbeddedTestData()
  args <- list(data = df_Training, variables = names(df_Training),
    method = "finalize", final_model = 1, final_k = 4, som_xdim = 5, som_ydim = 5,
    Relabel = FALSE, mixture_control = list(mixture_bootstrap_n = 0))
  calibrated <- suppressMessages(suppressWarnings(do.call(CreateClusterModel_SOM_MClust, args)))
  uncalibrated <- suppressMessages(suppressWarnings(do.call(.CreateClusterModel_SOM_MClust,
    c(args[setdiff(names(args), "mixture_control")], c(.ClusterSeeds(23492L, TRUE), list(.compute_crossfit = FALSE))))))
  expect_identical(calibrated$ModelInfo_SOM$som_codes, uncalibrated$ModelInfo_SOM$som_codes)
  columns <- c("Cluster", "Cluster_Hard", "Cluster_Soft",
    grep("^SoftProb_", names(calibrated$DataWithClusters), value = TRUE))
  expect_identical(calibrated$DataWithClusters[, columns], uncalibrated$DataWithClusters[, columns])
  expect_identical(rownames(calibrated$DataWithClusters), as.character(seq_len(nrow(df_Training))))
  expect_identical(rownames(uncalibrated$DataWithClusters), as.character(seq_len(nrow(df_Training))))
  expect_null(uncalibrated$ModelInfo_SOM$ProjectionReference$crossfit)
})

test_that("occupancy compares two estimated count distributions", {
  model <- ProjectionTestModel()
  result <- suppressMessages(suppressWarnings(Cluster_Project(model, EmbeddedTestData("Projection"))))
  n_nodes <- nrow(model$ModelInfo_SOM$som_codes)
  training_counts <- tabulate(model$DataWithClusters$SOM_Node, n_nodes)
  projected_counts <- tabulate(result$DataWithClusters$SOM_Node, n_nodes)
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
  expect_match(shift$Question[5], "No valid P value")
  expect_match(result$ProjectionFit$cohort_verdict, "^Distance shift")
  benchmark <- model$ModelInfo_SOM$ProjectionReference$crossfit$no_shift_benchmark
  expect_equal(nrow(benchmark), 5L)
  expect_equal(benchmark$N + benchmark$ReferenceN, rep(nrow(model$DataWithClusters), 5L))
})
