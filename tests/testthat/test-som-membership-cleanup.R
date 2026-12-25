test_that("person tables retain IDs, input order and unmapped residual rows", {
  df_Training <- EmbeddedTestData(variables = c("ParticipantID", paste0("Var", 1:3)))
  df_Training$Var1[c(2, 7)] <- NA_real_
  df_Training$ParticipantID[3] <- df_Training$ParticipantID[1]
  df_Training$ParticipantID[4] <- NA_character_
  model <- suppressMessages(suppressWarnings(CreateClusterModel_SOM_MClust(df_Training,
    paste0("Var", 1:3), id_var = "ParticipantID", method = "finalize", final_model = 1,
    final_k = 4, som_xdim = 5, som_ydim = 5, Relabel = FALSE)))
  tables <- list(model$DataWithClusters, model$DataWithClusters,
    model$DataWithClusters, model$ModelInfo_SOM$SOMFit$residuals,
    model$ModelInfo_SOM$ProjectionReference$crossfit$residuals,
    model$ModelInfo_SOM$ProjectionReference$crossfit$distances)
  for (df_Table in tables) {
    expect_equal(nrow(df_Table), nrow(df_Training))
    if (".row_id" %in% names(df_Table)) expect_identical(as.integer(df_Table$.row_id), seq_len(nrow(df_Training)))
    expect_identical(df_Table$ParticipantID, df_Training$ParticipantID)
  }
  expect_null(model$DataWithClusters$.row_id)
  expect_true(all(is.na(as.matrix(model$ModelInfo_SOM$SOMFit$residuals[c(2, 7), paste0("Resid_Var", 1:3)]))))
  expect_true(all(as.character(model$DataWithClusters$FitClass[c(2, 7)]) == "Not mapped (incomplete data)"))
  expect_identical(model$DataWithClusters$FitClass, model$DataWithClusters$FitClass)
  expect_null(model$ModelInfo)
  expect_true("mixture_models" %in% names(model$ModelInfo_MClust))
  expect_false("lpa_models" %in% names(model$ModelInfo_MClust))
  expect_true("InMixtureFit" %in% names(model$ModelFit$node))
  df_Projection <- EmbeddedTestData("Projection", c("ParticipantID", paste0("Var", 1:3)))[1:5, ]
  df_Projection$Var2[2] <- NA_real_
  result <- suppressMessages(suppressWarnings(Cluster_Project(model, df_Projection, benchmark_resamples = 5L)))
  for (df_Table in list(result$DataWithClusters, result$DataWithClusters, result$ProjectionFit$residuals)) {
    expect_equal(nrow(df_Table), nrow(df_Projection))
    expect_identical(df_Table$ParticipantID, df_Projection$ParticipantID)
    if (".row_id" %in% names(df_Table)) expect_identical(as.integer(df_Table$.row_id), seq_len(nrow(df_Projection)))
  }
  expect_true(is.na(result$ProjectionFit$residuals$Resid_Var2[2]))
  expect_true(all(is.finite(as.numeric(result$ProjectionFit$residuals[2, c("Resid_Var1", "Resid_Var3")]))))
  expect_false(is.na(result$DataWithClusters$Cluster[2]))
  expect_s3_class(result$DataWithClusters, "data.frame")
  expect_null(result$ModelFit$boundary_summary)
  expect_null(result$ModelFit$boundary_threshold_grid)
  expect_null(result$ModelInfo)
})

test_that("zero mapped people, singletons and two-person projections are supported", {
  model <- ProjectionTestModel()
  df_Projection <- EmbeddedTestData("Projection")[1:2, , drop = FALSE]
  for (n in 1:2) {
    result <- suppressMessages(suppressWarnings(Cluster_Project(model, df_Projection[seq_len(n), ], benchmark_resamples = 10L)))
    for (df_Table in list(result$ProjectionFit$cohort_shift, result$ProjectionFit$groups$neighbourhood_tests,
        result$ProjectionFit$groups$groups, result$ProjectionFit$groups$overall_excess)) {
      numeric <- df_Table[vapply(df_Table, is.numeric, logical(1))]
      expect_true(all(vapply(numeric, function(x) all(is.finite(x) | is.na(x)) && !any(is.nan(x)), logical(1))))
    }
    for (plot in result$ProjectionFit$plots) if (inherits(plot, "ggplot")) expect_warning(ggplot2::ggplot_build(plot), NA)
  }
  df_Projection[,] <- NA_real_
  for (n in 0:2) {
    expect_message(result <- Cluster_Project(model, df_Projection[seq_len(n), ], benchmark_resamples = 5L), "No projected people")
    expect_equal(nrow(result$DataWithClusters), n)
    expect_equal(nrow(result$ProjectionFit$residuals), n)
    expect_true(all(as.character(result$DataWithClusters$FitClass) == "Not mapped (incomplete data)"))
    expect_true(all(is.na(result$ProjectionFit$cohort_shift$P)))
    expect_true(all(is.na(result$ProjectionFit$cohort_shift$EffectSize)))
    expect_equal(nrow(result$ProjectionFit$groups$groups), 0L)
    expect_true(all(is.na(result$ProjectionFit$groups$screen_sensitivity$CandidateN)))
  }
})

test_that("non-finite clustering values are warned about and never mapped", {
  model <- ProjectionTestModel()
  df_Projection <- EmbeddedTestData("Projection")[1:4, ]
  df_Projection$Var1[1:3] <- c(Inf, -Inf, NaN)
  expect_warning(result <- suppressMessages(Cluster_Project(model, df_Projection, benchmark_resamples = 5L)), "Non-finite clustering values.*Var1")
  expect_true(all(is.na(result$DataWithClusters$SOM_Node[1:3])))
  expect_false(is.na(result$DataWithClusters$SOM_Node[4]))
  df_Training <- EmbeddedTestData()
  df_Training$Var2[1] <- Inf
  expect_warning(fitted <- suppressMessages(CreateClusterModel_SOM_MClust(df_Training,
    names(df_Training), method = "finalize", final_model = 1, final_k = 4,
    som_xdim = 6, som_ydim = 6, Relabel = FALSE)), "Non-finite clustering values.*Var2")
  expect_true(is.na(fitted$DataWithClusters$SOM_Node[1]))
  df_Training[] <- lapply(df_Training, function(x) rep(NA_real_, length(x)))
  expect_error(suppressMessages(CreateClusterModel_SOM_MClust(df_Training, names(df_Training),
    method = "finalize", final_model = 1, final_k = 4, som_xdim = 5, som_ydim = 5)), "No complete|not enough|missing|finite")
})

test_that("node and person probabilities use one unambiguous schema", {
  model <- ProjectionTestModel()
  result <- suppressMessages(suppressWarnings(Cluster_Project(model, EmbeddedTestData("Projection"), benchmark_resamples = 5L)))
  for (df_Table in list(model$DataWithClusters, model$DataWithClusters,
      result$DataWithClusters, result$DataWithClusters)) {
    expect_false(any(grepl("^prob_[0-9]+$", names(df_Table))))
    expect_false(any(c("max_prob", "uncertainty", "node_prob_assigned", "prob_assigned") %in% names(df_Table)))
    columns <- grep("^NodeProb_[0-9]+$", names(df_Table), value = TRUE)
    probability <- as.matrix(df_Table[, columns, drop = FALSE])
    expected <- probability[cbind(seq_len(nrow(df_Table)), match(paste0("NodeProb_", df_Table$Cluster %||% df_Table[[model$ClusterVariableName]]), columns))]
    expect_equal(df_Table$NodeProbAssigned, expected)
    expect_equal(df_Table$NodeUncertainty, 1 - df_Table$NodeProbMax)
  }
})
