test_that("node-clustering stability forwards only relevant SOM arguments in exploratory mode", {
  skip_if_not_installed("kohonen")
  skip_if_not_installed("aweSOM")
  skip_if_not_installed("dbscan")
  set.seed(123)
  df_Input <- data.frame(x = rep(c(-4, 4), each = 40) + rnorm(80, sd = .2),
    y = rep(c(-3, 3), each = 40) + rnorm(80, sd = .2))
  FitSOM <- SciDataReportR:::.CreateClusterModel_SOM_MClust
  for (pipeline in c("KMeans", "Hierarchical", "HDBSCAN")) {
    forwarded <- list()
    WithCapture <- function() {
      local_mocked_bindings(.CreateClusterModel_SOM_MClust = function(...) {
        args <- list(...)
        forwarded[[length(forwarded) + 1L]] <<- args
        do.call(FitSOM, args)
      }, .package = "SciDataReportR")
      args <- list(data = df_Input, variables = c("x", "y"), method = "exploratory",
        som_xdim = 3L, som_ydim = 3L, som_epochs = 5L, Relabel = FALSE,
        stability_resamples = 2L, stability_cores = 1L,
        mixture_control = list(mixture_bootstrap_n = 7L, mixture_em_itmax = 25L))
      if (pipeline == "HDBSCAN") {
        args$minPts_range <- 2L
        args$cluster_selection_epsilon_range <- 0
      } else args$k_range <- 2L
      constructor <- get(paste0("CreateClusterModel_SOM_", pipeline), asNamespace("SciDataReportR"))
      suppressMessages(suppressWarnings(do.call(constructor, args)))
    }
    model <- WithCapture()
    expect_equal(length(forwarded), 3L, info = pipeline)
    for (args in forwarded) {
      expect_false(any(names(args) %in% names(SciDataReportR:::.ClusterMixtureControl())), info = pipeline)
      expect_identical(args$som_epochs, 5L)
    }
    expect_true(!isFALSE(forwarded[[1]]$.compute_crossfit), info = pipeline)
    for (args in forwarded[-1L]) expect_identical(args$.compute_crossfit, FALSE)
    expect_equal(nrow(model$Stability$replicates), 2L, info = pipeline)
    expect_true(all(model$Stability$replicates$Status == "success"), info = pipeline)
    expect_equal(nrow(model$Stability$failures), 0L, info = pipeline)
    expect_identical(model$Specification$stability$som_grid$policy, "fixed_to_reference_fit")
    expect_equal(model$Specification$mixture_control$mixture_bootstrap_n, 7L)
    projection <- suppressMessages(suppressWarnings(Cluster_Project(model, df_Input[1:2, ],
      benchmark_resamples = 5L)))
    expect_false(anyNA(projection$DataWithClusters$Cluster), info = pipeline)
    constructor <- get(paste0("CreateClusterModel_SOM_", pipeline), asNamespace("SciDataReportR"))
    expect_error(constructor(df_Input, som_epohs = 5L), "Unknown.*som_epohs")
    expect_error(constructor(df_Input, mixture_bootstrap_n = 7L), "Unknown.*mixture_bootstrap_n")
  }
})
