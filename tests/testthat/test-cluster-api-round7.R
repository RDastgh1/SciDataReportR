test_that("root seeds and mixture controls resolve the documented defaults", {
  expect_identical(.ClusterSeeds(934521L, TRUE), list(seed_som = 934521L,
    seed_mixture = 93421L, seed_crossfit = 934523L, seed_stability = 934522L))
  expect_identical(.ClusterSeeds(93421L), list(seed = 93421L, seed_stability = 93422L))
  expect_error(.ClusterSeeds(1.5), "integer")
  expect_equal(.ClusterMixtureControl()$mixture_em_itmax, 1000L)
  expect_null(.ClusterMixtureControl(list(mixture_timeout_seconds = NULL))$mixture_timeout_seconds)
  expect_error(.ClusterMixtureControl(list(emitmax = 10)), "Unknown")
  expect_error(.ClusterMixtureControl(list(1)), "named list")
  args <- names(formals(CreateClusterModel_SOM_MClust))
  expect_false(any(c("seed_som", "seed_mixture", "seed_crossfit", "seed_stability",
    ".compute_crossfit", ".NodeClusterFn", ".CandidatePairs", "novelty_alpha", "group_screen_alpha",
    "mixture_em_itmax", "candidate_min_nodes_per_cluster", "min_nodes_per_parameter",
    "min_participants_per_node") %in% args))
  for (name in c("MClust", "KMeans", "PCA_MClust", "PCA_KMeans", "HDBSCAN", "Gower_PAM", "LatentClass", "MCA_MClust")) {
    args <- names(formals(get(paste0("CreateClusterModel_", name))))
    expect_true("seed" %in% args)
    expect_false(any(c("stability_seed", "seed_stability") %in% args))
  }
  expect_error(CreateClusterModel_SOM_MClust(data.frame(A = 1:4), seed_som = 1), "unused argument")
  expect_error(CreateClusterModel_SOM_MClust(data.frame(A = 1:4), method = "explore"), "arg")
})

test_that("all thirteen workflows project their selected exploratory and finalized fits", {
  df_Numeric <- EmbeddedTestData()[1:160, ]
  df_Categorical <- as.data.frame(lapply(df_Numeric, function(x) factor(cut(x,
    breaks = unique(stats::quantile(x, probs = seq(0, 1, length.out = 4))), include.lowest = TRUE))))
  names <- c("MClust", "KMeans", "PCA_MClust", "PCA_KMeans", "HDBSCAN", "Gower_PAM", "LatentClass", "MCA_MClust",
    "Hierarchical", "SOM_Hierarchical", "SOM_KMeans", "SOM_HDBSCAN", "SOM_MClust")
  for (name in names) {
    needed <- switch(name, LatentClass = "poLCA", MCA_MClust = "FactoMineR", HDBSCAN = "dbscan", SOM_HDBSCAN = "dbscan", "cluster")
    if (!requireNamespace(needed, quietly = TRUE)) next
    if (!requireNamespace("tidyLPA", quietly = TRUE)) next
    fn <- get(paste0("CreateClusterModel_", name))
    expect_identical(eval(formals(fn)$method), c("exploratory", "finalize"))
    categorical <- name %in% c("LatentClass", "MCA_MClust", "Gower_PAM")
    df_Input <- if (categorical) df_Categorical else df_Numeric
    for (mode in c("exploratory", "finalize")) {
      density <- grepl("HDBSCAN", name, fixed = TRUE)
      args <- list(data = df_Input, variables = names(df_Input), method = mode)
      if (density) {
        if (mode == "exploratory") args <- c(args, list(minPts_range = 2L, cluster_selection_epsilon_range = 0)) else
          args <- c(args, list(final_minPts = 2L, final_cluster_selection_epsilon = 0))
      } else {
        args[[if (mode == "exploratory") "k_range" else "final_k"]] <- 2L
        if (grepl("MClust", name)) args[[if (mode == "exploratory") "models" else "final_model"]] <- 1L
      }
      if (grepl("^SOM_", name)) args <- c(args, list(som_xdim = 6L, som_ydim = 6L, som_epochs = 5L,
        Relabel = FALSE, mixture_control = list(mixture_timeout_seconds = NULL)))
      if (name == "LatentClass") args$nrep <- 2L
      model <- suppressWarnings(suppressMessages(do.call(fn, args)))
      expect_null(model$ModelFit$individual, info = name)
      expect_s3_class(model$plots$fit_plot, "ggplot")
      expect_equal(nrow(model$DataWithClusters), nrow(df_Input))
      expect_true("Cluster" %in% names(model$DataWithClusters))
      if (grepl("^SOM_", name)) {
        expect_true(any(is.finite(model$DataWithClusters$SOM_Distance_CrossFit)))
        expect_false(any(c("Flag_Outlier", "Flag_Unusual", "Flag_BeyondTraining") %in% names(model$DataWithClusters)))
        expect_setequal(levels(model$DataWithClusters$FitClass), SciDataReportR:::.SOMFitClassLevels)
      }
      projection_args <- list(object = model, data = df_Input[1:2, , drop = FALSE])
      if (grepl("^SOM_", name)) projection_args$benchmark_resamples <- 5L
      projected <- suppressWarnings(suppressMessages(do.call(Cluster_Project, projection_args)))
      expect_null(projected$ModelFit)
      expect_null(projected$NoveltyGroups)
      expect_equal(nrow(projected$DataWithClusters), 2L, info = paste(name, mode))
      if (name == "SOM_HDBSCAN") expect_identical(class(model)[1], "Pipeline_SOM_HDBSCAN")
    }
  }
})

test_that("candidate person summaries use blended probability for the reported cluster", {
  nodes <- .SOMNodePosteriorTable(list(cluster = c(1L, 2L, 2L),
    prob = matrix(c(.8, .2, .4, .6, .3, .7), nrow = 3L, byrow = TRUE)))
  codes <- matrix(c(0, 1, 2), ncol = 1L)
  people <- matrix(c(.1, .8, 1.5), ncol = 1L)
  for (assignment in c("soft", "hard")) {
    soft <- .SOMSoftProjection(people, codes, nodes, n_nodes = 3L)
    cluster <- if (assignment == "soft") soft$cluster else nodes$Cluster[c(1, 2, 2)]
    probability <- soft$probability[cbind(1:3, cluster)]
    summary <- .SOMCandidateAssignmentSummary(people, codes, nodes, c(1, 2, 2), assignment, n_nodes = 3L)
    expect_equal(summary$mean_membership, mean(probability))
    expect_equal(summary$min_membership, min(tapply(probability, cluster, mean)))
  }
})

test_that("grid caps preserve the target and kappa remains descriptive", {
  limits <- .SOMGridLimits(18000, 15, 3, 30, NULL)
  expect_equal(limits$target, 26L)
  expect_gte(limits$cap, limits$target)
  expect_equal(.SOMGridLimits(18000, 15, 3, 30, 450)$cap, 21L)
  screen <- structure(list(settings = list(n = 18000, p = 15, jitter_sd = .25),
    table = data.frame(Side = 7:28, QuantizationError = 2,
      SmoothedOnePersonNodeShare = 0, SmoothedEmptyNodeShare = 0, KappaSeed = .2, KappaJitter = .1,
      TopographicError = .01, Trustworthiness = .95)), class = "SOMGridScreen")
  selected <- SOM_SelectGrid(screen)
  expect_equal(selected$selection$side, 26L)
  expect_setequal(names(selected$selection$ceilings), c("sparsity", "cap"))
  high_noise <- SOM_SelectGrid(screen, noise_sd = 0.75)
  expect_false(any(selected$table$FinerThanNoise))
  expect_true(all(high_noise$table$FinerThanNoise))
  expect_identical(high_noise$selection$side, selected$selection$side)
  expect_identical(selected$table$KappaJitter, screen$table$KappaJitter)
})

test_that("shared SOM workflows honor explicit, automatic and reused grids in both modes", {
  df_Training <- EmbeddedTestData(variables = paste0("Var", 1:2))
  for (name in c("SOM_KMeans", "SOM_Hierarchical", "SOM_HDBSCAN")) {
    fn <- get(paste0("CreateClusterModel_", name))
    expect_true(all(c("seed", "som_xdim", "som_ydim", "map_from", "grid_screen_args") %in% names(formals(fn))))
    expect_false(any(c("seed_som", "seed_kmeans", "seed_hdbscan", "seed_stability") %in% names(formals(fn))))
    for (design in c("explicit", "automatic")) for (mode in c("exploratory", "finalize")) {
      args <- list(data = df_Training, variables = names(df_Training), method = mode,
        som_epochs = 5L, Relabel = FALSE, seed = 934521L)
      if (name == "SOM_HDBSCAN") {
        args[[if (mode == "exploratory") "minPts_range" else "final_minPts"]] <- 2L
        args[[if (mode == "exploratory") "cluster_selection_epsilon_range" else "final_cluster_selection_epsilon"]] <- 0
      } else args[[if (mode == "exploratory") "k_range" else "final_k"]] <- 2L
      if (design == "explicit") args <- c(args, list(som_xdim = 4L, som_ydim = 4L)) else
        args$grid_screen_args <- list(refits = 2L, pair_sample = 30L, trust_sample = 25L)
      model <- suppressMessages(suppressWarnings(do.call(fn, args)))
      expect_equal(model$Specification$seeds$seed_som, 934521L)
      if (name == "SOM_HDBSCAN") {
        expect_equal(model$Specification$seeds$seed_hdbscan, 93421L)
        expect_equal(model$Specification$seeds$seed_stability, 93422L)
      } else {
        expect_equal(model$Specification$seeds$seed_stability, 934522L)
        if (name == "SOM_KMeans") expect_equal(model$Specification$seeds$seed_kmeans, 93421L)
      }
      if (design == "explicit") {
        expect_equal(model$Specification$preprocessing$SOM$som_xdim_used, 4L)
        expect_null(model$ModelInfo_SOM$grid_screen)
        if (mode == "exploratory") reference <- model
      } else expect_s3_class(model$ModelInfo_SOM$grid_screen, "SOMGridScreen")
      projected <- suppressMessages(suppressWarnings(Cluster_Project(model, df_Training[1:2, ], benchmark_resamples = 5L)))
      expect_equal(nrow(projected$DataWithClusters), 2L)
    }
    args$som_xdim <- args$som_ydim <- NULL
    args$map_from <- reference
    reused <- suppressMessages(suppressWarnings(do.call(fn, args)))
    expect_equal(reused$Specification$preprocessing$SOM$som_xdim_used, 4L)
    expect_equal(reused$Specification$seeds$seed_som, reference$Specification$seeds$seed_som)
  }
})

test_that("MCA mixtures retain person assignments for four made-up yes-no items", {
  skip_if_not_installed("FactoMineR")
  df_Items <- as.data.frame(lapply(c(1L, 2L, 4L, 8L), function(n) {
    factor(rep(rep(c("No", "Yes"), each = n), length.out = 200L))
  }))
  names(df_Items) <- paste0("Item", 1:4)
  for (mode in c("exploratory", "finalize")) {
    args <- list(data = df_Items, variables = names(df_Items), method = mode)
    if (mode == "exploratory") args <- c(args, list(k_range = 2L, models = 1L)) else
      args <- c(args, list(final_k = 2L, final_model = 1L))
    model <- suppressMessages(suppressWarnings(do.call(CreateClusterModel_MCA_MClust, args)))
    expect_equal(length(model$DataWithClusters$Cluster), 200L)
    expect_false(anyNA(model$DataWithClusters$Cluster))
    expect_s3_class(model$Specification$preprocessing$MCAObject$mcaresults, "MCA")
    projection <- suppressMessages(suppressWarnings(Cluster_Project(model, df_Items[1:3, ])))
    expect_equal(nrow(projection$DataWithClusters), 3L)
    expect_false(anyNA(projection$DataWithClusters$Cluster))
    training_projection <- suppressMessages(suppressWarnings(Cluster_Project(model, df_Items)))
    expect_identical(training_projection$DataWithClusters$Cluster, model$DataWithClusters$Cluster)
  }
})
