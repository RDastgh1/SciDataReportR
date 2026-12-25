test_that("assigned probabilities and summaries describe the reported cluster", {
  for (assignment in c("soft", "hard")) {
    model <- ProjectionTestModel(assignment)
    result <- suppressMessages(suppressWarnings(Cluster_Project(model, EmbeddedTestData("Projection"))))
    for (individual in list(model$DataWithClusters, result$DataWithClusters,
        result$DataWithClusters)) {
      probability <- as.matrix(model$ModelFit$node[, grep("^NodeProb_[0-9]+$", names(model$ModelFit$node)), drop = FALSE])
      expected <- probability[cbind(individual$SOM_Node, individual$Cluster)]
      expect_equal(individual$NodeProbAssigned, expected)
      if (assignment == "soft") {
        columns <- grep("^SoftProb_", names(individual), value = TRUE)
        probability <- as.matrix(individual[, columns, drop = FALSE])
        expected <- probability[cbind(seq_len(nrow(individual)),
          match(paste0("SoftProb_", individual$Cluster), columns))]
      }
      expect_equal(individual$MembershipProbability, expected)
    }
    individual <- result$DataWithClusters
    summary <- individual %>%
      dplyr::group_by(.data$Cluster) %>%
      dplyr::summarise(mean_probability = mean(.data$MembershipProbability), .groups = "drop")
    expect_equal(result$ProjectionFit$by_cluster$MeanProbability, summary$mean_probability)
    plot <- result$ProjectionFit$plots$individual_ProbAssignedDensity
    expect_equal(plot$data$MembershipProbability, individual$MembershipProbability)
    if (assignment == "soft") {
      expect_true(any(abs(individual$MembershipProbability - individual$NodeProbAssigned) > 1e-08))
    }
  }
})

test_that("numeric tibble widgets match data frames and projection preserves RNG", {
  model <- ProjectionTestModel()
  df_Projection <- EmbeddedTestData("Projection")
  set.seed(219)
  before <- .Random.seed
  frame <- suppressMessages(suppressWarnings(Cluster_Project(model, as.data.frame(df_Projection))))
  expect_identical(.Random.seed, before)
  tibble <- suppressMessages(suppressWarnings(Cluster_Project(model, tibble::as_tibble(df_Projection))))
  expect_identical(.Random.seed, before)
  for (type in c("Circular", "Line")) {
    frame_values <- frame$ProjectionFit$plots[[type]]$x
    tibble_values <- tibble$ProjectionFit$plots[[type]]$x
    expect_equal(tibble_values$nVars, ncol(df_Projection))
    expect_equal(tibble_values$realValues, frame_values$realValues)
    expect_true(any(is.finite(tibble_values$realValues)))
  }
  rm(".Random.seed", envir = globalenv())
  invisible(suppressMessages(suppressWarnings(Cluster_Project(model, df_Projection))))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("SOM arguments reject typos and removed controls", {
  model <- ProjectionTestModel()
  df_Projection <- EmbeddedTestData("Projection")
  expect_error(Cluster_Project(model, df_Projection, novlety_alpha = .01), "unused argument.*novlety_alpha")
  for (argument in c("far_distance_quantile", "high_dist_quantile", "low_prob_threshold")) {
    fit_error <- tryCatch(do.call(CreateClusterModel_SOM_MClust,
      c(list(data = EmbeddedTestData()), stats::setNames(list(.9), argument))), error = identity)
    projection_error <- tryCatch(do.call(Cluster_Project,
      c(list(model, df_Projection), stats::setNames(list(.9), argument))), error = identity)
    expect_s3_class(fit_error, "error")
    expect_match(conditionMessage(projection_error), argument)
    expect_match(conditionMessage(fit_error), argument)
  }
  expect_error(Cluster_Project(model, new_df = df_Projection), "unused argument.*new_df")
})
