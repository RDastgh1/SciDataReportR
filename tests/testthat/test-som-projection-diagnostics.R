test_that("size-matched ranges cover every effect and preserve random state", {
  df_Training <- EmbeddedTestData()
  distance <- abs(df_Training$Var1)
  nodes <- as.integer(cut(df_Training$Var2, breaks = 12))
  clusters <- as.integer(cut(df_Training$Var3, breaks = 4))
  set.seed(112)
  before <- .Random.seed
  small <- .SOMSizeMatchedBenchmark(distance, nodes, clusters, 10L, .05)
  large <- .SOMSizeMatchedBenchmark(distance, nodes, clusters, 1000L, .05)
  expect_identical(.Random.seed, before)
  expect_true(all(is.finite(as.matrix(small))))
  expect_true(all(is.finite(as.matrix(large))))
  expect_true(all(large$NoShiftHigh - large$NoShiftLow < small$NoShiftHigh - small$NoShiftLow))
  expect_identical(large, .SOMSizeMatchedBenchmark(distance, nodes, clusters, 1000L, .05))
  singleton <- .SOMSizeMatchedBenchmark(distance, nodes, clusters, 1L, .05)
  expect_true(all(is.finite(as.matrix(singleton))))
  huge <- .SOMSizeMatchedBenchmark(distance, nodes, clusters, 10000000L, .05, resamples = 3L)
  expect_true(all(is.finite(as.matrix(huge))))
  expect_equal(small$NoShiftLow[c(2, 4, 5)], c(0, 0, 0))
  rm(".Random.seed", envir = globalenv())
  invisible(.SOMSizeMatchedBenchmark(distance, nodes, clusters, 1L, .05, resamples = 5L))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  expect_error(.SOMSizeMatchedBenchmark(distance, nodes, clusters, 1L, .05, resamples = 0), "benchmark_resamples")
})

test_that("a candidate must qualify at its own screen and recur directly", {
  rows <- seq_len(nrow(EmbeddedTestData()))
  df_Group <- tibble::tibble(Group = 1L, N = 12L, Members = list(rows[1:12]), Candidate = TRUE)
  df_Other <- df_Group
  df_Other$Members <- list(rows[13:24])
  one_screen <- list(`0.01` = df_Other, `0.05` = df_Group, `0.1` = df_Other)
  result <- .SOMRecurringGroups(df_Group, one_screen, 2L, .5)
  expect_type(.SOMRecurringGroups(df_Group[integer(), ], one_screen, 2L, .5)$Label, "character")
  expect_false(result$Candidate)
  expect_equal(result$NScreens, 1L)
  expect_equal(result$Label, "unusual-profile group, found at one screen level")
  df_Other$Members <- list(rows[c(1:6, 13:18)])
  recurring <- list(`0.01` = df_Other, `0.05` = df_Group)
  result <- .SOMRecurringGroups(df_Group, recurring, 2L, .5)
  expect_true(result$Candidate)
  expect_equal(result$ScreensSupported[[1]], c(.01, .05))
  df_Group$Candidate <- FALSE
  expect_false(.SOMRecurringGroups(df_Group, recurring, 2L, .5)$Candidate)
})

test_that("exclusive node ownership uses covering Holm P and group-number ties", {
  model <- ProjectionTestModel()
  adjacent <- .SOMGridAdjacency(model$ModelInfo_SOM$som_grid$pts)
  neighbourhoods <- lapply(seq_len(nrow(adjacent)), function(i) which(adjacent[i, ]))
  pairs <- which(!adjacent & upper.tri(adjacent), arr.ind = TRUE)
  overlap <- vapply(seq_len(nrow(pairs)), function(i)
    length(intersect(neighbourhoods[[pairs[i, 1]]], neighbourhoods[[pairs[i, 2]]])) > 0, logical(1))
  centres <- pairs[which(overlap)[1], ]
  components <- as.list(centres)
  shared <- intersect(neighbourhoods[[centres[1]]], neighbourhoods[[centres[2]]])
  p <- rep(1, nrow(adjacent))
  p[centres] <- c(.002, .001)
  owner <- .SOMGroupOwnership(components, neighbourhoods, p, nrow(adjacent))
  expect_true(all(owner[shared] == 2L))
  p[centres] <- .001
  expect_true(all(.SOMGroupOwnership(components, neighbourhoods, p, nrow(adjacent))[shared] == 1L))
})

test_that("novelty is independent of saved soft-n, kernel and assignment policy", {
  anchor <- ProjectionTestModel()
  reference <- NULL
  df_Projection <- EmbeddedTestData("Projection")
  planted <- scale(as.matrix(df_Projection[1:40, ]))
  training_sd <- vapply(EmbeddedTestData(), stats::sd, numeric(1))
  planted <- sweep(planted, 2, 3 * training_sd, "*")
  planted <- sweep(planted, 2, colMeans(EmbeddedTestData()) + 20 * training_sd, "+")
  df_Planted <- df_Projection[1:40, ]
  df_Planted[] <- as.data.frame(planted)
  df_Projection <- rbind(df_Projection, df_Planted)
  for (kernel in c("inverse", "gaussian")) for (n in c(1L, 3L, 5L)) for (assignment in c("soft", "hard")) {
    model <- ReassignProjectionTestModel(anchor, n, kernel, assignment)
    result <- suppressWarnings(suppressMessages(Cluster_Project(model, df_Projection, benchmark_resamples = 25L)))
    individual <- result$DataWithClusters
    invariant <- list(person = individual[, c("SOM_Node", "SOM_Distance", "NoveltyP", "Flag_Outlier", "Flag_Unusual", "Flag_NewGroupMember")],
      groups = result$ProjectionFit$groups$groups[, c("Group", "Nodes", "N", "Members", "Candidate", "ScreensSupported", "NScreens")])
    if (is.null(reference)) reference <- invariant else expect_identical(invariant, reference)
    groups <- result$ProjectionFit$groups$groups
    expect_true(any(groups$Candidate))
    expect_true(all(is.finite(individual$SoftMargin[individual$Flag_NewGroupMember])))
    expect_true(all(is.finite(individual$SoftEntropy[individual$Flag_NewGroupMember])))
    expect_equal(sum(groups$N), length(unique(unlist(groups$Members))))
    expect_false(anyDuplicated(unlist(groups$Members)) > 0L)
    summary <- result$ProjectionFit$summary
    expect_equal(summary$N[summary$Metric == "New-group members"], sum(groups$N[groups$Candidate]))
    expect_equal(summary$N[summary$Metric == "New-group members"] / summary$OutOf[summary$Metric == "New-group members"],
      sum(groups$N[groups$Candidate]) / nrow(individual))
    for (i in seq_len(nrow(groups))) {
      expected <- sort(unique(individual$Cluster[individual$.row_id %in% groups$Members[[i]]]))
      expect_equal(groups$Clusters[[i]], expected)
    }
    if (kernel == "gaussian") {
      alone <- suppressWarnings(suppressMessages(Cluster_Project(model, df_Projection[1, , drop = FALSE], benchmark_resamples = 5L)))
      columns <- grep("^SoftProb_", names(individual), value = TRUE)
      # Gaussian weights can differ by a few bits between single-row and batch calculations.
      expect_equal(alone$DataWithClusters[, columns], individual[1, columns],
                   tolerance = 8 * .Machine$double.eps)
    }
  }
})

test_that("boundary fields, FitClass and shared tables remain consistent", {
  model <- ProjectionTestModel()
  training <- model$DataWithClusters
  expect_equal(as.character(training$FitClass), ifelse(training$DistanceFit == "Outlier", "Outlier",
    ifelse(training$DistanceFit == "Unusual", "Unusual profile",
      ifelse(training$Flag_BoundaryParticipant, "Uncertain membership", "Good fit"))))
  model$Specification$projection$boundary_margin_threshold <- .173
  model$Specification$projection$boundary_entropy_threshold <- .637
  model <- ReassignProjectionTestModel(model, 5L, "gaussian", "hard")
  df_New <- EmbeddedTestData("Projection")[1:15, ]
  df_New[1, ] <- df_New[1, ] + 100
  df_New[15, 1] <- NA_real_
  result <- suppressWarnings(suppressMessages(Cluster_Project(model, df_New, benchmark_resamples = 10L)))
  columns <- c("SoftEntropy", "SoftMargin", "Flag_BoundaryParticipant", "BoundaryReason", "MembershipProbability",
    grep("^SoftProb_", names(model$DataWithClusters), value = TRUE))
  for (df_Table in list(model$DataWithClusters, model$DataWithClusters, result$DataWithClusters,
      result$DataWithClusters, result$DataWithClusters)) expect_true(all(columns %in% names(df_Table)))
  individual <- result$DataWithClusters
  expect_false(is.na(individual$Cluster[15]))
  expect_equal(individual$VariablesUsed[15], 2L)
  expect_true(all(is.finite(as.numeric(individual[15, setdiff(columns, "BoundaryReason")]))))
  expected <- ifelse(individual$Flag_NewGroupMember, "Member of candidate new group",
    ifelse(individual$Flag_Outlier, "Outlier", ifelse(individual$DistanceFit == "Unusual", "Unusual profile",
      ifelse(individual$Flag_BoundaryParticipant, "Uncertain membership", "Good fit"))))
  expected[is.na(individual$SOM_Node)] <- "Not mapped (incomplete data)"
  expect_equal(as.character(individual$FitClass), expected)
  expect_true(individual$Flag_Outlier[1])
  expect_true(all(is.finite(as.numeric(individual[1, grep("^SoftProb_|^SoftEntropy$|^SoftMargin$", names(individual))]))))
  summary <- result$ProjectionFit$boundary_summary
  expect_equal(sum(summary$Share), 1)
  expect_equal(sum(summary$N[summary$BoundaryReason != "not boundary"]), sum(individual$Flag_BoundaryParticipant, na.rm = TRUE))
  grid <- result$ProjectionFit$boundary_threshold_grid
  expect_named(grid, c("Margin", "Entropy", "BoundaryPct"))
  expect_equal(grid[1:15, 1:2], tibble::as_tibble(expand.grid(Margin = c(.10, .15, .20, .25, .30), Entropy = c(.50, .60, .70))))
  expect_equal(nrow(grid), 16L)
  expect_equal(grid$BoundaryPct[16], mean(individual$Flag_BoundaryParticipant, na.rm = TRUE))
  expect_equal(grid, result$ProjectionFit$boundary_threshold_grid)
  expect_true(all(c("BoundaryShare", "MeanEntropy", "MedianEntropy", "MeanMargin", "MedianMargin") %in% names(result$ProjectionFit$by_cluster)))
  expect_error(Cluster_Project(model, df_New, clear_membership_threshold = .7), "clear_membership_threshold")
})

test_that("median drift handles zero reference medians and legacy models project", {
  model <- ProjectionTestModel()
  model$ModelInfo_SOM$ProjectionReference$crossfit$variable_contribution$median_sq_residual[1] <- 0
  result <- suppressWarnings(suppressMessages(Cluster_Project(model, EmbeddedTestData("Projection"), benchmark_resamples = 25L)))
  drift <- result$ProjectionFit$variable_drift
  expect_true(is.na(tail(drift$MedianSqResidualRatio, 1)))
  expect_equal(drift$MedianSqResidualRatio, sort(drift$MedianSqResidualRatio, decreasing = TRUE, na.last = TRUE))
  gaussian <- ReassignProjectionTestModel(model, 3L, "gaussian")
  gaussian$Specification$projection$soft_bandwidth <- NULL
  legacy <- gaussian
  legacy$DataWithClusters$SOM_Distance_CrossFit <- NULL
  expect_error(Cluster_Project(legacy, EmbeddedTestData("Projection")), "refit")
  sparse <- suppressMessages(suppressWarnings(Cluster_Project(model, EmbeddedTestData("Projection"),
    unusual_alpha = .2, group_screen_alpha = .2, novel_group_min_screens = 5L, benchmark_resamples = 5L)))
  expect_false(any(sparse$ProjectionFit$groups$groups$Candidate))
  expect_match(sparse$ProjectionFit$groups$verdict, "only 4 are available")
  expect_identical(.SOMProjectionSettings(gaussian)$soft_bandwidth,
    .SOMProjectionSettings(ReassignProjectionTestModel(model, 3L, "gaussian"))$soft_bandwidth)
})


test_that("legacy Gaussian bandwidth can be recovered from saved training data", {
  model <- ReassignProjectionTestModel(ProjectionTestModel(), 3L, "gaussian")
  expected <- model$Specification$projection$soft_bandwidth
  model$Specification$projection$soft_bandwidth <- NULL
  model$DataWithClusters$SOM_Distance_Training <- NULL
  model$ModelInfo_SOM$som_model$distances <- NULL
  model$ModelInfo_SOM$som_model$data <- NULL
  model$ZScoreObject$ZScores <- NULL
  expect_equal(.SOMProjectionSettings(model)$soft_bandwidth, expected, tolerance = 1e-12)
  model$DataWithClusters <- NULL
  expect_error(.SOMProjectionSettings(model), "cannot be recovered from training")
})
