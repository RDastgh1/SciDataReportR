test_that("assigned probabilities and summaries describe the reported cluster", {
  for (assignment in c("soft", "hard")) {
    model <- ProjectionTestModel(assignment)
    result <- suppressMessages(suppressWarnings(ProjectCluster(model, EmbeddedTestData("Projection"))))
    for (individual in list(model$ProbFit$individual, result$ProjectionFit$individual,
        result$ProbFit$individual)) {
      expected <- model$ProbFit$node$prob_assigned[individual$SOM_Node]
      expect_equal(individual$node_prob_assigned, expected)
      if (assignment == "soft") {
        columns <- grep("^SoftProb_", names(individual), value = TRUE)
        probability <- as.matrix(individual[, columns, drop = FALSE])
        expected <- probability[cbind(seq_len(nrow(individual)),
          match(paste0("SoftProb_", individual$Cluster), columns))]
      }
      expect_equal(individual$prob_assigned, expected)
    }
    individual <- result$ProjectionFit$individual
    summary <- individual %>%
      dplyr::group_by(.data$Cluster) %>%
      dplyr::summarise(mean_probability = mean(.data$prob_assigned), .groups = "drop")
    expect_equal(result$ProjectionFit$by_cluster$mean_probability, summary$mean_probability)
    plot <- result$ProbFit$plots$individual_ProbAssignedDensity
    expect_equal(plot$data$prob_assigned, individual$prob_assigned)
    if (assignment == "soft") {
      expect_true(any(abs(individual$prob_assigned - individual$node_prob_assigned) > 1e-08))
    }
  }
})

test_that("numeric tibble widgets match data frames and projection preserves RNG", {
  model <- ProjectionTestModel()
  df_Projection <- EmbeddedTestData("Projection")
  set.seed(219)
  before <- .Random.seed
  frame <- suppressMessages(suppressWarnings(ProjectCluster(model, as.data.frame(df_Projection))))
  expect_identical(.Random.seed, before)
  tibble <- suppressMessages(suppressWarnings(ProjectCluster(model, tibble::as_tibble(df_Projection))))
  expect_identical(.Random.seed, before)
  for (type in c("Circular", "Line")) {
    frame_values <- frame$ProjectionFit$plots[[type]]$x
    tibble_values <- tibble$ProjectionFit$plots[[type]]$x
    expect_equal(tibble_values$nVars, ncol(df_Projection))
    expect_equal(tibble_values$realValues, frame_values$realValues)
    expect_true(any(is.finite(tibble_values$realValues)))
  }
  rm(".Random.seed", envir = globalenv())
  invisible(suppressMessages(suppressWarnings(ProjectCluster(model, df_Projection))))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("SOM arguments reject typos and share retired-threshold guidance", {
  model <- ProjectionTestModel()
  df_Projection <- EmbeddedTestData("Projection")
  expect_error(ProjectCluster(model, df_Projection, novlety_alpha = .01),
    "Unknown SOM projection argument.*novlety_alpha")
  for (argument in c("far_distance_quantile", "high_dist_quantile", "low_prob_threshold")) {
    fit_error <- tryCatch(do.call(CreateClusterModel_SOM_MClust,
      c(list(data = EmbeddedTestData()), stats::setNames(list(.9), argument))), error = identity)
    projection_error <- tryCatch(do.call(ProjectCluster,
      c(list(model, df_Projection), stats::setNames(list(.9), argument))), error = identity)
    expect_s3_class(fit_error, "error")
    expect_identical(conditionMessage(fit_error), conditionMessage(projection_error))
    expect_match(conditionMessage(fit_error), "Use novelty_alpha")
  }
  rlang::local_options(lifecycle_verbosity = "warning")
  expect_warning(result <- withCallingHandlers(suppressMessages(ProjectCluster(model,
    new_df = df_Projection)), warning = function(w) {
      if (!inherits(w, "lifecycle_warning_deprecated")) invokeRestart("muffleWarning")
    }), class = "lifecycle_warning_deprecated")
  expect_equal(nrow(result$DataWithClusters), nrow(df_Projection))
})
