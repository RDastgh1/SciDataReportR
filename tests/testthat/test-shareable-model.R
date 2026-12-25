
test_that("all shareable pipelines preserve assignments and bounded calibration", {
  for (pipeline in MaskedTestPipelines) {
    model <- MaskedTestModel(pipeline)
    df_New <- MaskedTestInputs(pipeline, "Projection")
    shareable <- suppressWarnings(Cluster_CreateShareableModel(model, sparse_nodes = "warn", allow_individual_values = TRUE))
    set.seed(812L)
    full_projection <- MaskedTestProject(model, df_New)
    full <- full_projection$DataWithClusters
    set.seed(812L)
    shared <- MaskedTestProject(shareable, df_New)
    people <- shared$DataWithClusters
    pooled <- pipeline %in% c("HDBSCAN", "Hierarchical", "Gower_PAM")
    if (pooled) expect_gte(mclust::adjustedRandIndex(people$Cluster, full$Cluster), .9, label = pipeline) else
      expect_identical(people$Cluster, full$Cluster, info = pipeline)
    if (!is.null(full$MembershipProbability)) expect_equal(people$MembershipProbability,
      full$MembershipProbability, tolerance = 1e-10, info = pipeline)
    if (!pooled) expect_true(max(abs(people$NoveltyP - full$NoveltyP), na.rm = TRUE) < .005, info = pipeline) else
      expect_true(all(people$NoveltyP >= 0 & people$NoveltyP <= 1), info = pipeline)
    expect_true(all(c("Distance shift", "Distance distribution", "Excess share below group-screen alpha",
      "Node occupancy", "Cluster prevalence") %in% shared$ProjectionFit$cohort_shift$Test))
    if (grepl("^SOM", pipeline)) {
      old <- full_projection$ProjectionFit$cohort_shift[1:5, c("NoShiftLow", "NoShiftHigh")]
      exported <- shared$ProjectionFit$cohort_shift[1:5, c("NoShiftLow", "NoShiftHigh")]
      expect_true(max(abs(as.matrix(old) - as.matrix(exported)), na.rm = TRUE) < .05, info = pipeline)
    }
    for (flag in c("Flag_Outlier", "Flag_BoundaryParticipant")) {
      if (!pooled && !is.null(full[[flag]])) expect_identical(people[[flag]], full[[flag]], info = paste(pipeline, flag))
    }
    CheckNoTrainingRows(shareable, nrow(model$DataWithClusters))
    CheckNoTrainingRows(full_projection, nrow(model$DataWithClusters), projected = TRUE)
    CheckNoTrainingRows(shared, nrow(model$DataWithClusters), projected = TRUE)
    expect_true(as.numeric(object.size(shareable)) < as.numeric(object.size(model)), info = pipeline)
    unforeseen <- MaskedTestProject(shareable, df_New[-1L])
    expect_identical(unforeseen$Specification$projection$calibration_source, "synthetic")
    expect_error(Cluster_Project(shareable, df_New, unusual_alpha = .05), "Exact cutoffs")
    path <- tempfile(fileext = ".rds")
    saveRDS(shareable, path)
    restored <- readRDS(path)
    unlink(path)
    set.seed(812L)
    expect_identical(MaskedTestProject(restored, df_New)$DataWithClusters, people)
  }
})

test_that("prepared shareable masks retain only aggregate recovery diagnostics", {
  for (pipeline in MaskedTestPipelines) {
    model <- MaskedTestModel(pipeline)
    variable <- model$vars_used[1L]
    prepared <- suppressMessages(Cluster_PrepareMask(model, variable))
    shareable <- suppressWarnings(Cluster_CreateShareableModel(prepared, sparse_nodes = "warn", allow_individual_values = TRUE))
    df_New <- MaskedTestInputs(pipeline, "Projection")[-1L]
    full <- MaskedTestProject(prepared, df_New, missing_variables = "mask")
    shared <- MaskedTestProject(shareable, df_New, missing_variables = "mask")
    if (!pipeline %in% c("HDBSCAN", "Hierarchical", "Gower_PAM")) {
      columns <- setdiff(names(full$DataWithClusters), "Flag_OutsideTrainingRange")
      expect_identical(shared$DataWithClusters[, columns], full$DataWithClusters[, columns], info = pipeline)
    } else expect_true(all(is.finite(shared$DataWithClusters$NoveltyP)), info = pipeline)
    expect_null(shareable$MaskedProjectionCache[[1L]]$recovery_assignments)
    expect_s3_class(Cluster_PlotMaskRecovery(shared), "ggplot")
    CheckNoTrainingRows(shareable, nrow(model$DataWithClusters))
  }
})

test_that("small-cell warnings and count suppression are explicit", {
  model <- suppressMessages(Cluster_PrepareMask(MaskedTestModel("KMeans"), "Var1"))
  expect_warning(shareable <- Cluster_CreateShareableModel(model), "Small cells")
  private <- suppressWarnings(Cluster_CreateShareableModel(model, suppress_counts = TRUE))
  check <- private$MaskedProjectionCache[[1L]]$mask_check
  expect_null(check$by_cluster[["N"]])
  expect_null(check$overall[["N"]])
  expect_equal(unname(rowSums(check$confusion)), rep(100, nrow(check$confusion)))
  expect_match(check$confusion_policy, "percentages")
})

test_that("shareable SOM structure reporting and explanations need no training rows", {
  model <- MaskedTestModel("SOM_MClust")
  shareable <- suppressWarnings(Cluster_CreateShareableModel(model, sparse_nodes = "warn", allow_individual_values = TRUE))
  expect_warning(projected <- suppressMessages(Cluster_Project(shareable, MaskedTestInputs("SOM_MClust", "Projection"))),
    "Structure test skipped.*training rows")
  expect_match(projected$ProjectionFit$structure$verdict, "descriptive only")
  expect_error(SOM_ExplainAssignment(shareable, row = 1L), "Training rows were removed")
  explanation <- SOM_ExplainAssignment(projected, row = 1L)
  expect_identical(explanation$settings$observed_variables, model$vars_used)
})

test_that("sparse SOM nodes never export one person's profile", {
  model <- ProjectionTestModel()
  vars <- model$vars_used
  z <- as.matrix(model$ZScoreObject$ZScores[, model$ZScoreVars])
  codes_of <- function(x) {
    out <- list()
    walk <- function(y) if (is.list(y) && !is.data.frame(y)) for (i in seq_along(y)) {
      if (identical(names(y)[i], "codes") && is.matrix(y[[i]])) out[[length(out) + 1L]] <<- y[[i]] else walk(y[[i]])
    }
    walk(unclass(x)); out
  }
  on_person <- function(codes) sum(apply(codes, 1L, function(r) min(sqrt(colSums((t(z) - r)^2)))) < 1e-6)
  kept <- suppressWarnings(Cluster_CreateShareableModel(model, sparse_nodes = "warn", allow_individual_values = TRUE))
  shrunk <- suppressWarnings(suppressMessages(Cluster_CreateShareableModel(model)))
  expect_gt(sum(vapply(codes_of(kept), on_person, numeric(1))), 0)
  expect_equal(sum(vapply(codes_of(shrunk), on_person, numeric(1))), 0)
  expect_identical(shrunk$Specification$sharing$sparse_nodes$action, "shrink")
  expect_gt(shrunk$Specification$sharing$sparse_nodes$flagged, 0)
  expect_warning(Cluster_CreateShareableModel(model, sparse_nodes = "warn", allow_individual_values = TRUE), "sparse SOM node")
  expect_message(suppressWarnings(Cluster_CreateShareableModel(model)), "sparse SOM node")
  df_New <- EmbeddedTestData("Projection")
  full <- suppressWarnings(suppressMessages(Cluster_Project(model, df_New, structure_test = FALSE)))$DataWithClusters
  shared <- suppressWarnings(suppressMessages(Cluster_Project(shrunk, df_New, structure_test = FALSE)))$DataWithClusters
  expect_gt(mean(shared$Cluster == full$Cluster), 0.9)
})
