test_that("all thirteen pipelines' candidate plots render in both modes", {
  df_Numeric <- EmbeddedTestData()[1:160, ]
  df_Categorical <- as.data.frame(lapply(df_Numeric, function(x) factor(cut(x,
    breaks = unique(stats::quantile(x, seq(0, 1, length.out = 4))), include.lowest = TRUE))))
  pipelines <- c("MClust", "KMeans", "PCA_MClust", "PCA_KMeans", "HDBSCAN", "Gower_PAM",
    "LatentClass", "MCA_MClust", "Hierarchical", "SOM_MClust", "SOM_KMeans",
    "SOM_Hierarchical", "SOM_HDBSCAN")
  for (pipeline in pipelines) {
    dependency <- switch(pipeline, LatentClass = "poLCA", MCA_MClust = "FactoMineR",
      HDBSCAN = "dbscan", SOM_HDBSCAN = "dbscan", "cluster")
    expect_true(requireNamespace(dependency, quietly = TRUE), info = pipeline)
    constructor <- get(paste0("CreateClusterModel_", pipeline), asNamespace("SciDataReportR"))
    categorical <- pipeline %in% c("LatentClass", "MCA_MClust", "Gower_PAM")
    df_Input <- if (categorical) df_Categorical else df_Numeric
    for (mode in c("exploratory", "finalize")) {
      args <- list(data = df_Input, variables = names(df_Input), method = mode)
      if (grepl("HDBSCAN", pipeline)) {
        args[[if (mode == "exploratory") "minPts_range" else "final_minPts"]] <- 2L
        args[[if (mode == "exploratory") "cluster_selection_epsilon_range" else "final_cluster_selection_epsilon"]] <- 0
      } else {
        args[[if (mode == "exploratory") "k_range" else "final_k"]] <- 2L
        if (grepl("MClust", pipeline)) args[[if (mode == "exploratory") "models" else "final_model"]] <- 1L
      }
      if (grepl("^SOM_", pipeline)) args <- c(args, list(som_xdim = 6L, som_ydim = 6L,
        som_epochs = 5L, Relabel = FALSE))
      if (pipeline == "LatentClass") args$nrep <- 2L
      model <- suppressWarnings(suppressMessages(do.call(constructor, args)))
      expect_true(inherits(suppressWarnings(ggplot2::ggplotGrob(model$plots$fit_plot)), "gtable"),
        info = paste(pipeline, mode))
    }
  }
})

test_that("dashed SOM membership series render across eligible and ineligible fits and stability", {
  df_Input <- EmbeddedTestData()[1:160, ]
  for (resamples in c(0L, 2L)) {
    model <- suppressWarnings(suppressMessages(CreateClusterModel_SOM_MClust(df_Input,
      # 16 nodes, 3 markers: every fit clears the nodes-per-variable floor, so the
      # ineligible series comes from Model 6 having more parameters than nodes
      names(df_Input), k_range = 2:3, models = c(1L, 6L), som_xdim = 4L, som_ydim = 4L,
      som_epochs = 5L, Relabel = FALSE, stability_resamples = resamples, stability_cores = 1L)))
    plot <- model$plots$fit_plot
    expect_true(any(plot$data$Eligible))
    expect_true(any(!plot$data$Eligible))
    expect_true(any(plot$data$Recommended))
    expect_setequal(unique(plot$data$Alpha), c(.25, 1))
    expect_true("Lowest cluster mean" %in% plot$data$Line)
    expect_identical(plot$layers[[1]]$aes_params$alpha, 1)
    expect_s3_class(suppressWarnings(ggplot2::ggplotGrob(plot)), "gtable")
    if (resamples) expect_true("Mean ARI" %in% plot$data$Metric)
  }
})

Round9DensityData <- function() {
  df_Input <- as.data.frame(vapply(1:6, function(j)
    rep(c(-8, 8), each = 100) + .15 * sin(seq_len(200) * (j + .3)), numeric(200)))
  names(df_Input) <- paste0("x", 1:6)
  df_Input
}

test_that("SOM HDBSCAN carries node clusters and noise to people in both modes", {
  df_Input <- Round9DensityData()
  df_Input[201, ] <- NA_real_
  for (mode in c("exploratory", "finalize")) {
    settings <- if (mode == "exploratory") list(minPts_range = 3L, cluster_selection_epsilon_range = 0) else
      list(final_minPts = 3L, final_cluster_selection_epsilon = 0)
    model <- suppressWarnings(suppressMessages(do.call(CreateClusterModel_SOM_HDBSCAN,
      c(list(data = df_Input, variables = names(df_Input), method = mode,
        som_xdim = 5L, som_ydim = 5L, som_epochs = 10L, Relabel = FALSE), settings))))
    people <- model$DataWithClusters
    node_cluster <- model$ModelInfo_HDBSCAN$node_cluster
    mapped <- !is.na(people$SOM_Node)
    expect_identical(model$Specification$projection$assignment, "hard")
    expect_false(anyNA(people$Cluster[mapped]))
    expect_true(all(is.na(people$Cluster[!mapped])))
    expect_identical(people$Cluster, as.integer(node_cluster[people$SOM_Node]))
    expect_identical(people$Cluster_Hard, people$Cluster)
    expect_identical(people$NodeCluster, people$Cluster)
    table <- model$ModelInfo_HDBSCAN$fit_table
    selected <- model$Specification$selected
    row <- table[table$MinPts == selected$minPts & table$Epsilon == selected$epsilon, ]
    expect_true("epsilon" %in% names(selected))
    expect_false("Epsilon" %in% names(selected))
    expect_equal(row$Classes, 2L)
    expect_equal(row$Classes, length(unique(node_cluster[node_cluster > 0])))
    expect_equal(row$NoiseProportion, mean(node_cluster == 0))
    expect_equal(row$ParticipantClasses, length(unique(people$Cluster[mapped & people$Cluster > 0])))
    expect_equal(row$ParticipantClasses, row$Classes)
    expect_equal(row$ParticipantNoiseProportion, mean(people$Cluster[mapped] == 0))
    projection <- suppressWarnings(suppressMessages(Cluster_Project(model, df_Input[c(1, 101, 201), ],
      benchmark_resamples = 5L)))
    expect_identical(projection$DataWithClusters$Cluster,
      as.integer(node_cluster[projection$DataWithClusters$SOM_Node]))
    expect_false(anyNA(projection$DataWithClusters$Cluster[1:2]))
    expect_true(is.na(projection$DataWithClusters$Cluster[3]))
    expect_identical(projection$DataWithClusters$Cluster_Hard, projection$DataWithClusters$Cluster)
    shift <- projection$ProjectionFit$cohort_shift
    expect_false(anyDuplicated(shift$EffectName) > 0L)
    expect_identical(shift$EffectName[4:5], c("Node occupancy (Jensen-Shannon divergence)",
      "Cluster prevalence (Jensen-Shannon divergence)"))
    expect_true(all(paste0("Cohort shift: ", shift$EffectName[4:5]) %in%
      projection$ProjectionFit$summary$Metric))
    expect_true(is.finite(shift$P[4]))
    expect_true(is.na(shift$P[5]))
  }
  noise <- suppressWarnings(suppressMessages(CreateClusterModel_SOM_HDBSCAN(df_Input,
    names(df_Input), method = "finalize", final_minPts = 24L, final_cluster_selection_epsilon = 0,
    som_xdim = 5L, som_ydim = 5L, som_epochs = 5L, Relabel = FALSE)))
  expect_true(all(noise$DataWithClusters$Cluster[1:200] == 0L))
  projected <- suppressWarnings(suppressMessages(Cluster_Project(noise, df_Input[1:2, ], benchmark_resamples = 5L)))
  expect_identical(projected$DataWithClusters$Cluster, c(0L, 0L))
  expect_true(all(projected$ProjectionFit$by_cluster$Cluster == 0L))
})

test_that("SOM constructors reject unknown forwarded arguments", {
  for (constructor in list(CreateClusterModel_SOM_KMeans, CreateClusterModel_SOM_Hierarchical,
      CreateClusterModel_SOM_HDBSCAN)) {
    expect_error(constructor(data.frame(x = 1:10), som_epohs = 5L), "Unknown.*som_epohs")
  }
})

test_that("nonpositive total excess has one explicit none row", {
  object <- list(DataWithClusters = data.frame(SOM_Node = 1L, Cluster = 1L),
    ProjectionFit = list(variable_drift = data.frame(Variable = c("a", "b", "c"),
      Label = c("First", "Second", "Third"), share_of_excess = c(1, 0, 0))))
  for (excess in list(c(0, 0, 0), c(1, -1, 0), c(1, -2, 0))) {
    object$ProjectionFit$variable_drift$excess_sq_residual <- excess
    summary <- SciDataReportR:::.ClusterProjectionSnapshot(object)
    rows <- startsWith(summary$Metric, "Excess residual contribution")
    expect_identical(summary$Metric[rows], paste("Excess residual contribution", 1:3))
    expect_identical(summary$Value[rows], c("none", NA_character_, NA_character_))
  }
  object$ProjectionFit$variable_drift$excess_sq_residual <- c(1, -.5, 0)
  summary <- SciDataReportR:::.ClusterProjectionSnapshot(object)
  expect_true("Excess residual contribution 1" %in% summary$Metric)
  expect_false("Excess residual contribution: none" %in% summary$Metric)
})
