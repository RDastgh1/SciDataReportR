test_that("masked SOM folds stay aligned when training rows were incomplete", {
  df_Training <- EmbeddedTestData()
  df_Training$Var1[c(2L, 7L)] <- NA_real_
  model <- suppressMessages(suppressWarnings(CreateClusterModel_SOM_MClust(
    df_Training, names(df_Training), method = "finalize", final_k = 4L, final_model = 1L,
    som_xdim = 5L, som_ydim = 5L, som_epochs = 5L, Relabel = FALSE,
    model_min_nodes_per_variable = 1, ClusterVariableName = "Phenotype")))
  df_New <- EmbeddedTestData("Projection")[-1L]
  prepared <- suppressMessages(PrepareMaskedProjection(model, "Var1"))
  expect_identical(prepared$MaskedProjectionCache[[1L]]$reference$n, 318L)
  expect_identical(prepared$MaskedProjectionCache[[1L]]$mask_check$overall$N, 318L)
  projected <- suppressMessages(ProjectCluster(prepared, df_New,
    missing_variables = "mask", structure_test = FALSE, benchmark_resamples = 5L))
  expect_false(anyNA(projected$DataWithClusters$Cluster))
  expect_identical(projected$DataWithClusters$Phenotype, projected$DataWithClusters$Cluster)
  expect_identical(projected$ClusterVariableName, "Phenotype")
  # Older objects can retain only the complete training matrix on the SOM.
  model$ZScoreObject$ZScores <- NULL
  legacy <- suppressMessages(PrepareMaskedProjection(model, "Var1"))
  expect_equal(legacy$MaskedProjectionCache[[1L]]$reference,
    prepared$MaskedProjectionCache[[1L]]$reference)
  structure <- suppressMessages(ProjectCluster(legacy, df_New, missing_variables = "mask",
    structure_n_perm = 99L, benchmark_resamples = 5L))$ProjectionFit$structure
  expect_identical(structure$variables, c("Var2", "Var3"))
  expect_s3_class(structure, "ClusterStructureComparison")
  expect_named(structure$plots, c("Heatmap", "Agreement", "DifferenceNetwork", "SideBySideNetwork", "Volcano"))
  expect_true(all(vapply(structure$plots, inherits, logical(1), "ggplot")))
  expect_identical(plot(structure), structure$plots$Heatmap)
})

test_that("empty and all-incomplete masked cohorts retain unmapped rows", {
  for (pipeline in MaskedTestPipelines) {
    model <- suppressMessages(PrepareMaskedProjection(MaskedTestModel(pipeline),
      MaskedTestModel(pipeline)$vars_used[1L]))
    shareable <- suppressWarnings(ShareableClusterModel(model))
    df_New <- MaskedTestInputs(pipeline, "Projection")[1:2, -1L, drop = FALSE]
    df_New[,] <- NA
    for (source in list(model, shareable)) for (n in c(0L, 2L)) {
      projected <- MaskedTestProject(source, df_New[seq_len(n), , drop = FALSE],
        missing_variables = "mask")
      expect_equal(nrow(projected$DataWithClusters), n)
      expect_true(all(is.na(projected$DataWithClusters$Cluster)))
      expect_true(all(as.character(projected$DataWithClusters$FitClass) == "Not mapped (incomplete data)"))
      expect_equal(length(projected$DataWithClusters$Flag_UnreliableCluster), n)
    }
  }
})
