test_that("synthetic references are safe, reproducible and use training scaling", {
  for (pipeline in MaskedTestPipelines) {
    model <- MaskedTestModel(pipeline)
    synthetic <- .ClusterGetSynthetic(model)
    expect_false(is.null(synthetic), info = pipeline)
    expect_true(all(vapply(synthetic$units, `[[`, integer(1), "n") >= 5L), info = pipeline)
    set.seed(913L)
    rng <- .Random.seed
    cohort <- .SimulateReference(model)
    expect_identical(.Random.seed, rng)
    expect_identical(cohort, .SimulateReference(model))
    expect_equal(nrow(cohort$data), max(2000, 5 * synthetic$training_n))
    proportions <- prop.table(table(factor(cohort$cluster, levels = names(synthetic$cluster_proportions))))
    expect_lt(max(abs(as.numeric(proportions) - as.numeric(synthetic$cluster_proportions))), .05, label = pipeline)
    for (v in synthetic$categorical) {
      observed <- prop.table(table(factor(as.character(model$DataWithClusters[[v]]), levels = synthetic$levels[[v]])))
      generated <- prop.table(table(factor(as.character(cohort$data[[v]]), levels = synthetic$levels[[v]])))
      expect_lt(max(abs(observed - generated)), .05, label = pipeline)
    }
    numeric <- synthetic$numeric
    if (length(numeric)) {
      parameters <- .ClusterProjectionParameters(model)
      training <- .ClusterObservedMatrix(parameters, model$DataWithClusters, numeric)
      generated <- .ClusterObservedMatrix(parameters, cohort$data, numeric)
      expect_lt(max(abs(colMeans(training, na.rm = TRUE) - colMeans(generated)) / apply(training, 2L, stats::sd, na.rm = TRUE)), .15, label = pipeline)
      ratio <- apply(generated, 2L, stats::sd) / apply(training, 2L, stats::sd, na.rm = TRUE)
      expect_true(all(ratio >= .8 & ratio <= 1.2), info = pipeline)
      expect_lt(max(abs(stats::cor(training, use = "pairwise.complete.obs") - stats::cor(generated))), .15, label = pipeline)
      for (unit in synthetic$units) expect_false(any(rowSums(abs(sweep(training, 2L, unit$mean, "-")), na.rm = FALSE) < 1e-10, na.rm = TRUE), info = pipeline)
    }
  }
})

test_that("synthetic mask calibration agrees with the exact reference", {
  for (pipeline in MaskedTestPipelines) {
    model <- MaskedTestModel(pipeline)
    mask <- model$vars_used[1L]
    training <- .ClusterResolveCalibration(model, mask)
    synthetic <- .ClusterSyntheticCalibration(model, mask)
    expect_identical(training$calibration_source, "training_rows")
    expect_identical(synthetic$calibration_source, "synthetic")
    expect_lte(abs(training$mask_check$overall$MeanARI - synthetic$mask_check$overall$MeanARI), .1, label = pipeline)
    recalls <- merge(training$mask_check$by_cluster, synthetic$mask_check$by_cluster, by = "Cluster")
    expect_lte(max(abs(recalls$Recall.x - recalls$Recall.y)), .15, label = pipeline)
    df_New <- MaskedTestInputs(pipeline, "Projection")
    P <- function(reference) .ClusterReferenceP(.ClusterMaskedScores(
      .ClusterParameterScore(reference$parameters, df_New, reference$observed), reference$moments), reference$reference)
    expect_lte(abs(mean(P(training) <= .01) - mean(P(synthetic) <= .01)), .02, label = pipeline)
    expect_true(is.finite(synthetic$mask_check$synthetic_baseline), info = pipeline)
    # Synthetic recovery is against full-variable assignments, not generating labels.
    cohort <- .SimulateReference(model)
    full <- .ClusterParameterScore(.ClusterProjectionParameters(model), cohort$data)
    masked <- .ClusterParameterScore(synthetic$parameters, cohort$data, synthetic$observed)
    expected <- .ClusterRecovery(full$cluster, masked$cluster, masked$boundary, full$boundary, mask, .ClusterProjectionParameters(model)$labels)
    expect_equal(synthetic$mask_check$overall$MeanARI, expected$overall$MeanARI, tolerance = 1e-10)
  }
})

test_that("person masks preserve complete results and count every person", {
  for (pipeline in MaskedTestPipelines) {
    model <- MaskedTestModel(pipeline)
    df_New <- MaskedTestInputs(pipeline, "Projection")
    set.seed(812L)
    complete <- MaskedTestProject(model, df_New)$DataWithClusters
    df_Partial <- df_New
    set.seed(913L)
    missing_rows <- sample.int(nrow(df_Partial), round(.2 * nrow(df_Partial)))
    missing_columns <- sample.int(ncol(df_Partial), length(missing_rows), replace = TRUE)
    for (j in seq_along(missing_rows)) df_Partial[missing_rows[j], missing_columns[j]] <- NA
    set.seed(812L)
    projection <- MaskedTestProject(model, df_Partial)
    people <- projection$DataWithClusters
    intact <- stats::complete.cases(df_Partial)
    expect_identical(people$Cluster[intact], complete$Cluster[intact], info = pipeline)
    expect_equal(people$NoveltyP[intact], complete$NoveltyP[intact], tolerance = 1e-12, info = pipeline)
    expect_equal(sum(projection$ProjectionFit$missingness$patterns$N), nrow(df_New))
    expect_false(anyNA(people$Cluster), info = pipeline)
    expect_lt(mean(people$NoveltyP <= .01), .05, label = pipeline)
    expect_equal(people$VariablesUsed, as.integer(rowSums(!is.na(df_Partial))))
  }
})

test_that("minimum coverage, renamed columns and marginal person scoring work", {
  model <- MaskedTestModel("MClust")
  df_New <- MaskedTestInputs("MClust", "Projection")[1:3, ]
  df_New[1, 1:3] <- NA
  df_New[2, 1:4] <- NA
  projection <- MaskedTestProject(model, df_New)
  expect_false(is.na(projection$DataWithClusters$Cluster[1]))
  expect_true(is.na(projection$DataWithClusters$Cluster[2]))
  parameters <- .ClusterProjectionParameters(model)
  observed <- model$vars_used[-1L]
  df_Person <- MaskedTestInputs("MClust", "Projection")[1, ]
  df_Person[1, 1] <- NA
  projected <- MaskedTestProject(model, df_Person)
  x <- .ClusterObservedMatrix(parameters, df_Person, observed)
  expected <- .ClusterGaussianScore(x, parameters$gaussian, match(observed, model$vars_used))$probability
  actual <- as.numeric(projected$DataWithClusters[1, paste0("Prob_", seq_len(ncol(expected)))])
  expect_equal(actual, as.numeric(expected), tolerance = 1e-8)
  df_Renamed <- MaskedTestInputs("MClust", "Projection")
  original <- MaskedTestProject(model, df_Renamed)
  names(df_Renamed)[1] <- "Renamed"
  mapped <- MaskedTestProject(model, df_Renamed, vars_cluster = c(Var1 = "Renamed"))
  expect_identical(mapped$DataWithClusters$Cluster, original$DataWithClusters$Cluster)
  expect_equal(mapped$DataWithClusters$NoveltyP, original$DataWithClusters$NoveltyP)
  expect_error(Cluster_Project(model, df_Renamed, vars_cluster = c("a", "b")), "training variable")
  expect_error(Cluster_Project(model, df_Renamed, min_observed = 2), "proportion")
})

test_that("sharing sensitivity is aggregate and random streams are restored", {
  model <- MaskedTestModel("SOM_MClust")
  set.seed(743L)
  rng <- .Random.seed
  shared <- suppressWarnings(suppressMessages(Cluster_CreateShareableModel(model)))
  expect_identical(.Random.seed, rng)
  sensitivity <- shared$Specification$sharing$sensitivity
  for (cohort in c("training", "synthetic")) {
    expect_true(sensitivity[[cohort]]$summary$Agreement >= 0 && sensitivity[[cohort]]$summary$Agreement <= 1)
    expect_true(sensitivity[[cohort]]$summary$NoveltyShiftMax >= 0)
  }
  CheckNoTrainingRows(shared, nrow(model$DataWithClusters))
  sweep <- suppressWarnings(suppressMessages(.Cluster_ShareSensitivity(model)))
  expect_identical(sweep$SparseMin, c(2L, 3L, 5L, 10L))
  expect_error(.Cluster_ShareSensitivity(shared), "full model")
  for (source in list(model, shared)) {
    invisible(MaskedTestProject(source, MaskedTestInputs("SOM_MClust", "Projection")[-1L]))
    expect_identical(.Random.seed, rng)
  }
})


test_that("unused SOM node-model copies and fold scorers are absent", {
  model <- MaskedTestModel("SOM_HDBSCAN")
  shared <- suppressWarnings(suppressMessages(Cluster_CreateShareableModel(model)))
  expect_null(shared$ProjectionParameters$node_model)
  expect_null(shared$ProjectionReference$parameters$node_model)
  expect_null(shared$FoldScorers)
})
