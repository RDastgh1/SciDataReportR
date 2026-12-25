Round14People <- function(n) {
  df_People <- as.data.frame(matrix(stats::rnorm(n * 3L), n, 3L))
  names(df_People) <- paste0("Measure", 1:3)
  df_People
}

test_that("distance and membership questions combine with explicit precedence", {
  policy <- SciDataReportR:::.SOMDistancePolicy(1999L, inform = FALSE)
  people <- data.frame(SOM_Node = c(1L, 1L, 1L, 1L, 1L, NA), Cluster = c(1L, 1L, 1L, 1L, 1L, NA),
    NoveltyP = c(.5, .2, .005, .0005, .0005, NA),
    Flag_BoundaryParticipant = c(FALSE, TRUE, TRUE, TRUE, TRUE, NA),
    Flag_NewGroupMember = c(FALSE, FALSE, FALSE, FALSE, TRUE, NA))
  fit <- SciDataReportR:::.SOMPersonFit(people, policy, TRUE)
  expect_identical(as.character(fit$DistanceFit), c("Typical", "Typical", "Unusual", "Outlier", "Outlier", NA))
  expect_identical(as.character(fit$Membership), c("Clear", "Uncertain", "Uncertain", "Uncertain", "Uncertain", NA))
  expect_identical(as.character(fit$FitClass), c("Good fit", "Uncertain membership", "Unusual profile", "Outlier",
    "Member of candidate new group", "Not mapped (incomplete data)"))
  expect_warning(SciDataReportR:::.SOMPersonFit(tibble::as_tibble(people[,
    setdiff(names(people), "Flag_NewGroupMember")]), policy, TRUE, training = TRUE), NA)
  hard <- SciDataReportR:::.SOMPersonFit(people, policy, FALSE)
  expect_true(all(hard$Membership[1:5] == "Not assessed"))
  expect_identical(as.character(hard$FitClass[2]), "Good fit")
  table <- SciDataReportR:::.ClusterPersonFitTable(fit)
  expect_true(all(vapply(table[-1], is.integer, logical(1))))
  expect_equal(table$Total[table$DistanceFit == "Total"], nrow(people))
  expect_equal(table$Uncertain[table$DistanceFit == "Outlier"], 2L)
})

test_that("finite-reference rules use the minimum p tail and reject retired thresholds", {
  expect_message(policy <- SciDataReportR:::.SOMDistancePolicy(50L), "Outlier.*minimum NoveltyP tail")
  expect_equal(policy$outlier_cutoff, 1 / 51)
  expect_identical(policy$outlier_rule, "minimum NoveltyP tail")
  expect_identical(policy$unusual_rule, "minimum NoveltyP tail")
  p <- SciDataReportR:::.SOMConformalP(c(1, 50, 51, 100), 1:50)
  people <- data.frame(SOM_Node = 1L, NoveltyP = p, Cluster = 1L)
  fit <- SciDataReportR:::.SOMPersonFit(people, policy, FALSE)
  expect_identical(fit$Flag_Outlier, p == 1 / 51)
  expect_error(Cluster_Project(structure(list(), class = "Pipeline_SOM_MClust"), data.frame(), novelty_alpha = .01),
    "use unusual_alpha and outlier_alpha")
  expect_error(SciDataReportR:::.SOMDistancePolicy(500, .001, .01), "outlier_alpha must be <= unusual_alpha")
})

test_that("training ranks and projected distance-fit summaries separate the two questions", {
  set.seed(815L)
  df_Training <- Round14People(500L)
  df_New <- Round14People(600L)
  model <- suppressWarnings(suppressMessages(CreateClusterModel_SOM_MClust(df_Training, names(df_Training),
    method = "finalize", final_k = 2L, final_model = 1L, som_xdim = 5L, som_ydim = 5L,
    som_epochs = 30L, Relabel = FALSE, mixture_control = list(mixture_bootstrap_n = 0L))))
  training <- model$DataWithClusters
  expect_equal(mean(training$DistanceFit != "Typical"), .01, tolerance = .002)
  expect_identical(training$FitClass == "Good fit", training$DistanceFit == "Typical" & training$Membership == "Clear")
  expect_identical(model$Specification$distance_fit$outlier_rule, "minimum NoveltyP tail")
  results <- lapply(list(df_New, transform(df_New, Measure1 = Measure1 + 3 * sd(df_Training$Measure1))),
    function(data) suppressWarnings(suppressMessages(Cluster_Project(model, data, benchmark_resamples = 10L))))
  share <- mean(results[[1]]$DataWithClusters$DistanceFit != "Typical")
  # The target is about 1%; sampling variation and held-out/full-map differences remain.
  expect_true(is.finite(share))
  expect_gte(share, .005)
  expect_lte(share, .03)
  shifted_share <- mean(results[[2]]$DataWithClusters$DistanceFit == "Outlier")
  cat(sprintf("Round 14 made-up data: training tail %.1f%%; same-population tail %.1f%%; shifted outliers %.1f%%.\n",
    100 * mean(training$DistanceFit != "Typical"), 100 * share, 100 * shifted_share))
  expect_gt(shifted_share, .1)
  for (result in c(results, list(suppressMessages(Cluster_Project(model, df_New[1, , drop = FALSE], benchmark_resamples = 5L)),
      suppressMessages(Cluster_Project(model, df_New[FALSE, ], benchmark_resamples = 5L)),
      suppressMessages(Cluster_Project(model, df_New[1:2, ] * NA_real_, benchmark_resamples = 5L))))) {
    people <- result$DataWithClusters
    expect_false(anyNA(people$FitClass))
    expect_equal(tail(result$ProjectionFit$fit_table$Total, 1), nrow(people))
    mapped <- !is.na(people$SOM_Node)
    for (column in c("DistanceFit", "Membership")) for (level in levels(people[[column]])) {
      row <- result$ProjectionFit$summary[result$ProjectionFit$summary$Metric == paste0(column, ": ", level), ]
      expect_equal(row$N, sum(people[[column]] == level, na.rm = TRUE))
      expect_equal(row$OutOf, sum(mapped))
    }
    row <- result$ProjectionFit$summary$Metric == "New-group screen (NoveltyP \u2264 0.05)"
    expect_match(result$ProjectionFit$summary$Note[row], "only to search for new groups")
    expect_false(any(result$ProjectionFit$summary$Metric %in% c("Outliers", "Unusual profiles")))
    expect_identical(result$ProjectionFit$cohort_shift$Test[3], "Excess share below group-screen alpha")
  }
})

test_that("package prcomp objects can project their own training scores", {
  set.seed(816L)
  df_Input <- as.data.frame(matrix(rnorm(400L), 80L, 5L))
  pca <- suppressMessages(PCA_CreateObject(df_Input, names(df_Input), Mode = "omics", backend = "prcomp", rotate = "none",
    center = TRUE, scale = FALSE, n_components = 3L, Relabel = FALSE))
  projected <- PCA_Project(df_Input, PCAInput = pca, center = TRUE, scale = FALSE)
  expect_equal(as.matrix(projected$Scores), as.matrix(pca$Scores), ignore_attr = TRUE)
})

test_that("every hard SOM workflow reports distance fit without assessed membership", {
  set.seed(817L)
  df_Training <- Round14People(100L)
  df_Training[51:100, ] <- df_Training[51:100, ] + 4
  for (pipeline in c("SOM_KMeans", "SOM_Hierarchical", "SOM_HDBSCAN")) {
    args <- list(data = df_Training, variables = names(df_Training), method = "finalize",
      som_xdim = 4L, som_ydim = 4L, som_epochs = 10L, Relabel = FALSE)
    if (pipeline == "SOM_HDBSCAN") {
      args$final_minPts <- 3L
      args$final_cluster_selection_epsilon <- 0
    } else args$final_k <- 2L
    model <- suppressWarnings(suppressMessages(do.call(get(paste0("CreateClusterModel_", pipeline)), args)))
    projection <- suppressWarnings(suppressMessages(Cluster_Project(model, df_Training[1:2, ], benchmark_resamples = 5L)))
    for (object in list(model, projection)) {
      people <- object$DataWithClusters
      expect_true(all(people$Membership == "Not assessed"), info = pipeline)
      expect_false(any(people$FitClass == "Uncertain membership"), info = pipeline)
      expect_false(anyNA(people$DistanceFit), info = pipeline)
      groups <- if (is.null(people$Flag_NewGroupMember)) rep(FALSE, nrow(people)) else people$Flag_NewGroupMember %in% TRUE
      expect_identical(people$FitClass == "Good fit", people$DistanceFit == "Typical" & !groups, info = pipeline)
    }
    expect_equal(tail(projection$ProjectionFit$fit_table$Total, 1), 2L)
  }
})

test_that("small training references report the fallback in the full object", {
  set.seed(818L)
  df_Training <- Round14People(50L)
  model <- suppressWarnings(suppressMessages(CreateClusterModel_SOM_MClust(df_Training, names(df_Training),
    method = "finalize", final_k = 2L, final_model = 1L, som_xdim = 4L, som_ydim = 4L,
    som_epochs = 10L, Relabel = FALSE, mixture_control = list(mixture_bootstrap_n = 0L))))
  df_New <- rbind(df_Training[1, ], data.frame(Measure1 = 100, Measure2 = 100, Measure3 = 100))
  expect_message(projection <- suppressWarnings(Cluster_Project(model, df_New, benchmark_resamples = 5L)),
    "Outlier.*minimum NoveltyP tail")
  people <- projection$DataWithClusters
  expect_identical(people$Flag_Outlier, people$NoveltyP == 1 / 51)
  expect_identical(projection$Specification$projection$distance_fit$n_ref, 50L)
  expect_identical(projection$Specification$projection$distance_fit$outlier_rule, "minimum NoveltyP tail")
  expect_false(people$Flag_Outlier[1])
  expect_true(people$Flag_Outlier[2])
})
