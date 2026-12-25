test_that("calibration uses finite scores and exact binomial intervals", {
  projection <- list(DataWithClusters = data.frame(NoveltyP = c(.001, .05, .1, .2, NA)))
  result <- Cluster_PlotNoveltyCalibration(projection, c(.05, .1), return_data = TRUE)
  expect_named(result, c("Plot", "CalibrationTable"))
  expect_s3_class(result$Plot, "ggplot")
  expect_equal(result$Plot$data, Cluster_PlotNoveltyCalibration(projection)$data)
  df_Check <- result$CalibrationTable
  expect_s3_class(df_Check, "tbl_df")
  expect_equal(df_Check$observed_share, c(.5, .75))
  expect_equal(df_Check$n, c(4L, 4L))
  expect_equal(unlist(df_Check[1, c("conf_low", "conf_high")], use.names = FALSE),
    as.numeric(stats::binom.test(2, 4)$conf.int))
  expect_s3_class(ggplot2::ggplot_build(Cluster_PlotNoveltyCalibration(projection)), "ggplot_built")
  empty <- list(DataWithClusters = data.frame(NoveltyP = c(NA_real_, NA_real_)))
  df_Empty <- Cluster_PlotNoveltyCalibration(empty, return_data = TRUE)$CalibrationTable
  expect_equal(df_Empty$threshold, c(.001, .01, .05, .1))
  expect_true(all(is.na(df_Empty$conf_low)))
  expect_equal(df_Empty$n, rep(0L, 4))
  expect_s3_class(ggplot2::ggplot_build(Cluster_PlotNoveltyCalibration(empty)), "ggplot_built")
  expect_equal(nrow(Cluster_PlotNoveltyCalibration(projection, numeric(), return_data = TRUE)$CalibrationTable), 0L)
  expect_error(Cluster_PlotNoveltyCalibration(projection, -1), "thresholds")
  expect_error(Cluster_PlotNoveltyCalibration(projection, return_data = NA), "ReturnData")
  expect_error(Cluster_PlotNoveltyCalibration(list()), "NoveltyP")
  projection$DataWithClusters$NoveltyP[1] <- Inf
  expect_error(Cluster_PlotNoveltyCalibration(projection), "NoveltyP")
})

test_that("same-population projection is empirically calibrated at nominal tails", {
  skip_if_not_installed("kohonen")
  skip_if_not_installed("aweSOM")
  skip_if_not_installed("tidyLPA")
  df_Data <- .WithClusterSeed(123L, as.data.frame(matrix(rnorm(900 * 3), ncol = 3)))
  model <- suppressMessages(suppressWarnings(CreateClusterModel_SOM_MClust(
    df_Data[1:450, ], names(df_Data), method = "finalize", final_model = 1, final_k = 2,
    som_xdim = 4, som_ydim = 4, som_epochs = 30L, Relabel = FALSE,
    model_min_nodes_per_variable = 1, structure_control = list(enabled = FALSE))))
  projected <- suppressMessages(suppressWarnings(Cluster_Project(model, df_Data[451:900, ], structure_test = FALSE)))
  df_Check <- Cluster_PlotNoveltyCalibration(projected, c(.05, .10), return_data = TRUE)$CalibrationTable
  expect_true(all(df_Check$conf_low <= df_Check$threshold & df_Check$conf_high >= df_Check$threshold),
    info = paste(capture.output(print(df_Check)), collapse = "\n"))
})

test_that("frozen person diagnostics are batch invariant and model input is immutable", {
  df_New <- EmbeddedTestData("Projection")
  vars_Columns <- c("Cluster", "MembershipProbability", "NoveltyP", "DistanceFit", "Membership",
    "Flag_BoundaryParticipant", "FitClass_Person")
  for (assignment in c("soft", "hard")) {
    model <- ProjectionTestModel(assignment)
    before <- serialize(model, NULL)
    Project <- function(data) suppressMessages(suppressWarnings(Cluster_Project(model, data,
      structure_test = FALSE, benchmark_resamples = 20L)))
    together <- Project(df_New)
    alone <- Project(df_New[1:8, ])
    vars_Selected <- c(vars_Columns, grep("^SoftProb_", names(together$DataWithClusters), value = TRUE))
    expect_identical(alone$DataWithClusters[vars_Selected], together$DataWithClusters[1:8, vars_Selected], info = assignment)
    reordered <- df_New[, rev(names(df_New))]
    reordered$Extra <- seq_len(nrow(df_New))
    expect_identical(Project(reordered)$DataWithClusters[vars_Selected], together$DataWithClusters[vars_Selected])
    expect_identical(serialize(model, NULL), before)
    fn_Model <- tempfile(fileext = ".rds")
    on.exit(unlink(fn_Model), add = TRUE)
    saveRDS(model, fn_Model)
    restored <- suppressMessages(suppressWarnings(Cluster_Project(readRDS(fn_Model), df_New,
      structure_test = FALSE, benchmark_resamples = 20L)))
    expect_identical(restored$DataWithClusters, together$DataWithClusters)
    expect_identical(restored$ProjectionFit$cohort_shift, together$ProjectionFit$cohort_shift)
    expect_true(is.finite(model$Specification$timing$fitting_seconds))
    expect_gte(together$Specification$timing$projection_seconds, 0)
  }
})

test_that("person fit removes group precedence and retains unmapped cases", {
  df_People <- data.frame(DistanceFit = factor(c(NA, "Outlier", "Unusual", "Typical", "Typical")),
    Membership = factor(c(NA, "Uncertain", "Uncertain", "Uncertain", "Clear")),
    FitClass = rep("Member of candidate new group", 5))
  result <- .ProjectionPersonFit(df_People)
  expect_identical(as.character(result$FitClass_Person), c("Not mapped", "Outlier", "Unusual profile",
    "Uncertain membership", "Good fit"))
  expect_identical(result$FitClass, df_People$FitClass)
  model <- ProjectionTestModel()
  df_New <- EmbeddedTestData("Projection")[1:2, ]
  df_New[,] <- NA_real_
  projected <- suppressMessages(suppressWarnings(Cluster_Project(model, df_New, structure_test = FALSE)))
  expect_identical(as.character(projected$DataWithClusters$FitClass_Person), rep("Not mapped", 2))
})

test_that("marker z-values always use frozen training means and SDs", {
  model <- ProjectionTestModel()
  df_New <- EmbeddedTestData("Projection")
  df_Shifted <- df_New
  marker <- model$vars_used[1]
  shift <- 2
  df_Shifted[[marker]] <- df_Shifted[[marker]] + shift
  Project <- function(data) suppressMessages(suppressWarnings(Cluster_Project(model, data,
    structure_test = FALSE, benchmark_resamples = 10L)))
  original <- Project(df_New)
  shifted <- Project(df_Shifted)
  z_name <- model$ZScoreVars[1]
  ScoredZ <- function(object) {
    # Residual plus the assigned frozen codebook reconstructs the actual
    # z-value scored by Cluster_Project, without adding a public score table.
    object$ProjectionFit$residuals[[paste0("Resid_", marker)]] +
      model$ModelInfo_SOM$som_codes[object$DataWithClusters$SOM_Node, z_name]
  }
  # Compare to a direct projection with the stored ZScoreObj, not a new fit.
  expected <- ZScore_Project(df_Shifted, variables = model$vars_used,
    parameters = model$ZScoreObject, ParameterInputType = "ZScoreObj", names_prefix = "Z_")
  expect_equal(ScoredZ(shifted), expected$ZScores[[z_name]], ignore_attr = TRUE)
  train_sd <- stats::sd(model$DataWithClusters[[marker]], na.rm = TRUE)
  expect_equal(ScoredZ(shifted) - ScoredZ(original),
    rep(shift / train_sd, nrow(df_New)), ignore_attr = TRUE)
})

test_that("p-value resolution records actual simulations without changing P", {
  model <- ProjectionTestModel()
  projected <- suppressMessages(suppressWarnings(Cluster_Project(model, EmbeddedTestData("Projection"),
    structure_n_perm = 99L, benchmark_resamples = 20L)))
  df_Shift <- projected$ProjectionFit$cohort_shift
  expect_equal(df_Shift$NResamples[match(c("Node occupancy", "Marker structure"), df_Shift$Test)], c(2000L, 99L))
  expect_equal(df_Shift$PResolution[match(c("Node occupancy", "Marker structure"), df_Shift$Test)], c(1 / 2001, .01))
  expect_true(all(is.na(df_Shift$NResamples[1:3])))
  expect_true(is.na(df_Shift$PResolution[df_Shift$Test == "Cluster prevalence"]))
  expect_true(all(projected$ProjectionFit$structure$global$NResamples == 99L))
  expect_identical(.FormatResampledP(c(0, .01, .001, NA, .2), c(NA, .01, .01, NA, NA)),
    c("< 1e-16", "< 0.01", "< 0.01", "NA", "0.2"))
  expect_identical(.FormatResampledP(numeric()), character())
  expect_error(.FormatResampledP(.5, 0), "resolution")
  expect_true(is.na(.SOMOccupancyTest(1, 1)$resamples))
  settings <- projected$Specification$projection
  expect_equal(settings$no_shift$resamples, 20L)
  expect_equal(settings$no_shift$projected_n, nrow(projected$DataWithClusters))
  expect_true(settings$no_shift$replacement)
  expect_equal(settings$no_shift$two_sided_probs, c(.025, .975))
  expect_equal(settings$novel_group$screen_levels, c(.01, .05, .1))
  expect_false(settings$novel_group$include_centre)
  expect_equal(settings$novel_group$beta_binomial_prior_strength, 10)
  expect_equal(settings$novel_group$min_screens, 2)
  expect_equal(settings$novel_group$min_overlap, .5)
  expect_true("MedianZ" %in% names(projected$ProjectionFit$groups$groups))
})

test_that("candidate groups expose their members' median z-profile", {
  model <- ProjectionTestModel()
  df_New <- EmbeddedTestData("Projection")
  df_New[1:40, ] <- .WithClusterSeed(73L, matrix(rnorm(40 * ncol(df_New), 6, .05), ncol = ncol(df_New)))
  projected <- suppressMessages(suppressWarnings(Cluster_Project(model, df_New,
    structure_test = FALSE, benchmark_resamples = 10L)))
  groups <- projected$ProjectionFit$groups$groups
  expect_gt(nrow(groups), 0)
  expect_true(any(groups$Candidate))
  alone <- suppressMessages(suppressWarnings(Cluster_Project(model, df_New[1:8, ],
    structure_test = FALSE, benchmark_resamples = 10L)))
  vars_Columns <- c("Cluster", "MembershipProbability", "NoveltyP", "DistanceFit", "Membership",
    "Flag_BoundaryParticipant", "FitClass_Person", grep("^SoftProb_", names(alone$DataWithClusters), value = TRUE))
  expect_identical(alone$DataWithClusters[vars_Columns], projected$DataWithClusters[1:8, vars_Columns])
  expect_false(any(alone$DataWithClusters$Flag_NewGroupMember))
  expect_true(any(projected$DataWithClusters$Flag_NewGroupMember[1:40]))
  z <- ZScore_Project(df_New, variables = model$vars_used, parameters = model$ZScoreObject,
    ParameterInputType = "ZScoreObj", names_prefix = "Z_")$ZScores
  for (i in seq_len(nrow(groups))) {
    rows <- match(groups$Members[[i]], projected$DataWithClusters$.row_id)
    expect_equal(unname(groups$MedianZ[[i]]), unname(apply(z[rows, ], 2, stats::median)))
  }
})

test_that("inverse soft assignment uses only matching codebook nodes", {
  codes <- rbind(c(0, 0), c(0, 0), c(2, 2))
  df_Nodes <- data.frame(NodeProb_1 = c(.9, .3, 0), NodeProb_2 = c(.1, .7, 1))
  result <- .SOMSoftProjection(matrix(c(0, 0), nrow = 1), codes, df_Nodes, n_nodes = 3L)
  expect_equal(as.numeric(result$weights), c(.5, .5, 0))
  expect_equal(as.numeric(result$probability), c(.6, .4))
  single <- .SOMSoftProjection(matrix(c(2, 2), nrow = 1), codes, df_Nodes, n_nodes = 3L)
  expect_equal(as.numeric(single$probability), c(0, 1))
})

test_that("structure detects dependence with identical marginal distributions", {
  df_A <- .WithClusterSeed(48L, {
    a <- rnorm(300)
    data.frame(A = a, B = .85 * a + sqrt(1 - .85^2) * rnorm(300), C = rnorm(300))
  })
  df_B <- df_A
  df_B$B <- .WithClusterSeed(49L, sample(df_B$B))
  expect_identical(sort(df_A$B), sort(df_B$B))
  df_Control <- .WithClusterSeed(50L, {
    a <- rnorm(300)
    data.frame(A = a, B = .85 * a + sqrt(1 - .85^2) * rnorm(300), C = rnorm(300))
  })
  # Independent same-copula draw with exactly the same empirical marginals.
  for (v in names(df_Control)) df_Control[[v]][order(df_Control[[v]])] <- sort(df_A[[v]])
  changed <- suppressMessages(Cluster_CompareStructure(df_A, df_B, by = "overall", n_perm = 199L, n_splits = 20L))
  same <- suppressMessages(Cluster_CompareStructure(df_A, df_Control, by = "overall", n_perm = 199L, n_splits = 20L))
  expect_lt(changed$global$P[1], .05)
  expect_gt(same$global$P[1], .05)
  expect_equal(changed$global$PResolution, rep(1 / 200, 2))
  monotone <- df_B
  monotone[] <- lapply(monotone, exp)
  transformed <- suppressMessages(Cluster_CompareStructure(df_A, monotone, by = "overall", n_perm = 199L, n_splits = 20L))
  expect_identical(changed$global, transformed$global)
})
