CheckProjectionAlias <- function(model, df_New) {
  expected <- suppressWarnings(suppressMessages(Cluster_Project(model, data = df_New)))
  positional <- suppressWarnings(suppressMessages(Cluster_Project(model, df_New)))
  expect_equal(positional$DataWithClusters, expected$DataWithClusters)
  expect_error(Cluster_Project(model, new_df = df_New), "unused argument.*new_df")
}

test_that("generic dispatch rejects aliases without forcing unrelated arguments", {
  changed <- FALSE
  object <- structure(list(), class = "unsupported")
  expect_error(Cluster_Project(object, data.frame(), lazy = {changed <- TRUE; NULL}), "unused argument.*lazy")
  expect_false(changed)
  expect_error(Cluster_Project(object, data.frame(), new_df = {changed <- TRUE; stop("must not evaluate")}),
    "unused argument.*new_df")
  expect_false(changed)
})

test_that("data works and new_df is rejected across numeric, PCA and distance methods", {
  rlang::local_options(lifecycle_verbosity = "warning")
  skip_if_not_installed("mclust")
  set.seed(122)
  df_Test <- EmbeddedTestData()
  df_Projection <- EmbeddedTestData("Projection")
  for (constructor in list(CreateClusterModel_MClust, CreateClusterModel_PCA_MClust)) {
    model <- suppressWarnings(constructor(df_Test, names(df_Test), method = "finalize", final_k = 2, final_model = 1))
    CheckProjectionAlias(model, df_Projection)
  }
  for (constructor in list(CreateClusterModel_KMeans, CreateClusterModel_PCA_KMeans, CreateClusterModel_Gower_PAM)) {
    model <- suppressWarnings(constructor(df_Test, names(df_Test), method = "finalize", final_k = 2))
    CheckProjectionAlias(model, df_Projection)
  }
  if (requireNamespace("dbscan", quietly = TRUE)) {
    model <- suppressWarnings(CreateClusterModel_HDBSCAN(df_Test, names(df_Test), method = "finalize", final_minPts = 5, final_cluster_selection_epsilon = 0))
    CheckProjectionAlias(model, df_Projection)
  }
})

test_that("data works and new_df is rejected across categorical methods", {
  rlang::local_options(lifecycle_verbosity = "warning")
  skip_if_not_installed("poLCA")
  skip_if_not_installed("FactoMineR")
  set.seed(123)
  df_Test <- EmbeddedTestData(variables = paste0("CatVar", 1:3))
  df_Projection <- EmbeddedTestData("Projection", paste0("CatVar", 1:3))
  model <- suppressWarnings(CreateClusterModel_LatentClass(df_Test, names(df_Test), method = "finalize", final_k = 2, nrep = 1))
  CheckProjectionAlias(model, df_Projection)
  model <- suppressWarnings(CreateClusterModel_MCA_MClust(df_Test, names(df_Test), method = "finalize", final_k = 2, final_model = 1))
  CheckProjectionAlias(model, df_Projection)
})

test_that("data works and new_df is rejected across SOM methods and rejection methods", {
  rlang::local_options(lifecycle_verbosity = "warning")
  model <- ProjectionTestModel()
  CheckProjectionAlias(model, EmbeddedTestData("Projection"))
  if (requireNamespace("dbscan", quietly = TRUE)) {
    df_Test <- model$DataWithClusters[, model$vars_used]
    density <- suppressWarnings(suppressMessages(CreateClusterModel_SOM_HDBSCAN(df_Test,
      names(df_Test), method = "finalize", final_minPts = 3,
      final_cluster_selection_epsilon = 0, som_xdim = 4, som_ydim = 4)))
    CheckProjectionAlias(density, EmbeddedTestData("Projection"))
  }
  for (class_name in c("Pipeline_SOM_HDBSCAN_Exploratory", "unsupported")) {
    object <- structure(list(), class = class_name)
    expect_error(Cluster_Project(object, data = data.frame()), "requires|not a supported")
    expect_error(Cluster_Project(object, new_df = data.frame()), "unused argument.*new_df")
  }
})


test_that("projection snapshots round probabilities and retain each effect's full verdict", {
  effects <- c("Distance shift", "Distance distribution", "Excess share below group-screen alpha",
    "Node occupancy", "Cluster prevalence")
  verdict <- paste0(paste(paste0(effects, " = 0.123 [no-shift 0.000, 0.500]"), collapse = "; "),
    "; cluster prevalence has no valid P value: report effect and range descriptively; ",
    "its range excludes map and mixture training uncertainty and is too narrow")
  df_People <- data.frame(Cluster = 1L, SOM_Node = 1L, FitClass = "Good fit",
    NoveltyP = .123456, SOMDist_percentile_train = .987654,
    Flag_BoundaryParticipant = FALSE)
  object <- list(DataWithClusters = df_People, ProjectionFit = list(
    cohort_verdict = verdict, cohort_shift = data.frame(Test = effects)))
  snapshot <- SciDataReportR:::.ClusterProjectionSnapshot(object)
  expect_identical(snapshot$Value[snapshot$Metric == "Median NoveltyP"], "0.123")
  expect_identical(snapshot$Value[snapshot$Metric == "Median distance percentile"], "0.988")
  expect_false("Boundary" %in% snapshot$Metric)
  rows <- grepl("^Cohort shift: ", snapshot$Metric)
  expect_identical(snapshot$Metric[rows], paste0("Cohort shift: ", effects))
  expect_identical(snapshot$Value[rows], rep("0.123 [no-shift 0.000, 0.500]", 5))
  expect_match(tail(snapshot$Note[rows], 1), "no valid P value")
  expect_identical(tail(snapshot$Note[rows], 1), paste0(
    "cluster prevalence has no valid P value: report effect and range descriptively; ",
    "its range excludes map and mixture training uncertainty and is too narrow"))
  expect_true(all(is.na(snapshot$N[rows])))
  object$DataWithClusters$NoveltyP <- object$DataWithClusters$SOMDist_percentile_train <- NA_real_
  snapshot <- SciDataReportR:::.ClusterProjectionSnapshot(object)
  expect_true(all(is.na(snapshot$Value[snapshot$Metric %in%
    c("Median NoveltyP", "Median distance percentile")])))
})
