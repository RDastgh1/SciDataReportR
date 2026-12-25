Round17Inputs <- function(categorical = FALSE) {
  if (categorical) {
    patterns <- expand.grid(rep(list(c("No", "Yes")), 4L), stringsAsFactors = FALSE)
    names(patterns) <- paste0("Item", 1:4)
    patterns <- patterns[rep(seq_len(16L), c(20L, rep(4L, 14L), 20L)), ]
    patterns[] <- lapply(patterns, factor, levels = c("No", "Yes"))
    rownames(patterns) <- NULL
    return(patterns)
  }
  SciDataReportR:::.WithClusterSeed(839L, {
    x <- matrix(rnorm(128L * 3L, sd = .45), 128L, 3L)
    x[65:128, ] <- x[65:128, ] + 4
    x[128L, ] <- 30
    result <- as.data.frame(x)
    names(result) <- paste0("Measure", 1:3)
    result
  })
}
.Round17Models <- new.env(parent = emptyenv())
Round17Model <- function(pipeline) {
  if (is.null(.Round17Models[[pipeline]])) {
    data <- Round17Inputs(pipeline %in% c("LatentClass", "MCA_MClust"))
    args <- list(data = data, variables = names(data), method = "finalize")
    if (grepl("HDBSCAN", pipeline)) {
      args$final_minPts <- 4L
      args$final_cluster_selection_epsilon <- 0
    } else args$final_k <- 2L
    if (grepl("MClust", pipeline)) args$final_model <- 1L
    if (grepl("^PCA_|^MCA_", pipeline)) args$components <- 2L
    if (pipeline == "LatentClass") args$nrep <- 2L
    if (startsWith(pipeline, "SOM_")) {
      args$som_xdim <- args$som_ydim <- 4L
      args$som_epochs <- 5L
      args$Relabel <- FALSE
    }
    .Round17Models[[pipeline]] <- suppressWarnings(suppressMessages(do.call(
      get(paste0("CreateClusterModel_", pipeline)), args)))
  }
  .Round17Models[[pipeline]]
}

test_that("probability exports share names, normalized weights and long assignments", {
  for (pipeline in c("SOM_MClust", "MClust", "LatentClass", "KMeans", "HDBSCAN")) {
    model <- Round17Model(pipeline)
    before <- model
    wide <- suppressMessages(Cluster_ExportProbabilities(model))
    long <- suppressMessages(Cluster_ExportProbabilities(model, format = "long"))
    columns <- grep("^Prob_[0-9]+$", names(wide), value = TRUE)
    keep <- !is.na(wide$Cluster) & wide$Cluster > 0L
    expect_true(any(keep), info = pipeline)
    expect_equal(rowSums(as.matrix(wide[keep, columns])), rep(1, sum(keep)), ignore_attr = TRUE, tolerance = 1e-8)
    expect_equal(nrow(long), sum(keep) * length(columns) + sum(wide$Cluster == 0L, na.rm = TRUE))
    expect_identical(long$Assigned, long$Cluster == wide$Cluster[long$.row_id])
    expect_true(all(c(".row_id", "Cluster", "MembershipProbability", "Membership", "DistanceFit", "NoveltyP", "FitClass") %in% names(wide)))
    expect_type(wide$Cluster, "integer")
    for (column in columns) expect_identical(attr(wide[[column]], "label"),
      paste("Probability of cluster", sub("Prob_", "", column, fixed = TRUE)))
    hard <- pipeline %in% c("KMeans", "HDBSCAN")
    expect_identical(attr(wide, "hard_assignments"), hard)
    if (hard) {
      expect_message(Cluster_ExportProbabilities(model), "Hard assignments")
      expect_true(all(as.matrix(wide[keep, columns]) %in% c(0, 1)))
    } else {
      source <- if (pipeline == "SOM_MClust") sub("Prob_", "SoftProb_", columns, fixed = TRUE) else columns
      expect_equal(unname(as.matrix(wide[keep, columns])), unname(as.matrix(model$DataWithClusters[keep, source])))
    }
    if (pipeline == "HDBSCAN") {
      noise <- wide$Cluster == 0L
      expect_true(any(noise))
      expect_true(all(is.na(as.matrix(wide[noise, columns]))))
      expect_true(all(is.na(long$Probability[long$Cluster == 0L])))
    }
    expect_identical(model, before)
  }
})

test_that("exports preserve identifier labels and exclude unmapped long rows", {
  model <- Round17Model("SOM_MClust")
  model$id_var <- "PersonID"
  model$DataWithClusters$PersonID <- seq_len(nrow(model$DataWithClusters))
  attr(model$DataWithClusters$PersonID, "label") <- "Person identifier"
  projected_data <- model$DataWithClusters[1:3, c(model$vars_used, "PersonID")]
  attr(projected_data$PersonID, "label") <- "Person identifier"
  projected_data[3, model$vars_used] <- NA
  projected <- suppressWarnings(suppressMessages(Cluster_Project(model, projected_data, benchmark_resamples = 5L)))
  expect_message(wide <- Cluster_ExportProbabilities(projected), "1 unmapped")
  long <- suppressMessages(Cluster_ExportProbabilities(projected, format = "long"))
  expect_identical(wide$PersonID, projected_data$PersonID)
  expect_identical(attr(wide$PersonID, "label"), "Person identifier")
  expect_identical(attr(long$PersonID, "label"), "Person identifier")
  expect_true(all(is.na(as.matrix(wide[3L, grep("^Prob_", names(wide)), drop = FALSE]))))
  expect_equal(nrow(long), 4L)
  expect_false(3L %in% long$PersonID)
  expect_identical(attr(wide, "unmapped_n"), 1L)
  minimal <- suppressMessages(Cluster_ExportProbabilities(projected, include = character()))
  expect_named(minimal, c("Prob_1", "Prob_2", "MembershipProbability"))
  corrupt <- Round17Model("SOM_MClust")
  corrupt$DataWithClusters$SoftProb_1[1] <- 2
  expect_error(Cluster_ExportProbabilities(corrupt), "sum to 1")
  empty <- projected
  empty$DataWithClusters <- empty$DataWithClusters[FALSE, ]
  expect_equal(nrow(Cluster_ExportProbabilities(empty, format = "long")), 0L)
})

Round17CheckPlots <- function(plots) {
  if (inherits(plots, "ggplot")) {
    expect_false(any(c("subtitle", "caption") %in% names(plots$labels)))
    title <- plots$labels$title
    return(invisible(NULL))
  }
  if (is.list(plots) && !is.data.frame(plots)) invisible(lapply(plots, Round17CheckPlots))
}

test_that("all thirteen pipeline plot lists omit subtitles and captions", {
  pipelines <- c("MClust", "KMeans", "PCA_MClust", "PCA_KMeans", "HDBSCAN", "Gower_PAM",
    "LatentClass", "MCA_MClust", "Hierarchical", "SOM_MClust", "SOM_KMeans", "SOM_Hierarchical", "SOM_HDBSCAN")
  for (pipeline in pipelines) {
    model <- Round17Model(pipeline)
    Round17CheckPlots(model$plots)
    Round17CheckPlots(model$ModelFit$plots)
    expect_s3_class(ggplot2::ggplotGrob(model$plots$fit_plot), "gtable")
    projected_data <- model$DataWithClusters[1:2, model$vars_used, drop = FALSE]
    options <- if (startsWith(pipeline, "SOM_")) list(benchmark_resamples = 5L) else list()
    projected <- suppressWarnings(suppressMessages(do.call(Cluster_Project, c(list(model, projected_data), options))))
    Round17CheckPlots(projected$ProjectionFit$plots)
  }
  exports <- getNamespaceExports("SciDataReportR")
  expect_false(any(c("PlotClusterProfiles", "PlotClusterAssignment", "PlotClusterPrevalence") %in% exports))
  expect_false("PlotGroupProfiles" %in% exports)
  expect_error(Cluster_PlotMap(data.frame(A = 1:3, B = 1:3, Cluster = 1L), "A", "B", subtitle = "removed"), "unused argument")
  soft <- SOM_PlotSoftMembership(Round17Model("SOM_MClust"), shading_n = 1000L)
  Round17CheckPlots(soft$plots)
  for (plot in soft$plots) expect_s3_class(ggplot2::ggplotGrob(plot), "gtable")
  map <- SOM_PlotMap(Round17Model("SOM_MClust"))
  Round17CheckPlots(map)
  expect_s3_class(ggplot2::ggplotGrob(map), "gtable")
})

test_that("MCA projection recomputes coordinates and responds to category changes", {
  model <- Round17Model("MCA_MClust")
  variables <- model$vars_used
  data <- Round17Inputs(TRUE)[c(1L, 96L), ]
  first <- suppressMessages(Cluster_Project(model, data))
  changed <- data
  changed[1L, ] <- data[2L, ]
  second <- suppressMessages(Cluster_Project(model, changed))
  scores <- model$Specification$preprocessing$MCAVariables
  expect_false(isTRUE(all.equal(as.numeric(first$DataWithClusters[1L, scores]),
    as.numeric(second$DataWithClusters[1L, scores]))))
  expect_false(first$DataWithClusters$Cluster[1] == second$DataWithClusters$Cluster[1])
  expect_equal(second$DataWithClusters$Cluster[1], first$DataWithClusters$Cluster[2])
  reversed <- suppressMessages(Cluster_Project(model, data[2:1, ]))
  expect_equal(reversed$DataWithClusters[, scores], first$DataWithClusters[2:1, scores], ignore_attr = TRUE)
  internal <- data
  fit <- model$Specification$preprocessing$MCAObject$mcaresults
  for (variable in variables) internal[[variable]] <- factor(
    levels(fit$call$X[[variable]])[match(as.character(data[[variable]]),
      model$Specification$preprocessing$categorical_levels[[variable]])], levels = levels(fit$call$X[[variable]]))
  expected <- FactoMineR::predict.MCA(fit, newdata = internal)$coord[, seq_along(scores), drop = FALSE]
  expect_equal(unname(as.matrix(first$DataWithClusters[, scores])), unname(expected), tolerance = 1e-12)
  expect_message(suppressWarnings(CreateClusterModel_MCA_MClust(Round17Inputs(TRUE), variables,
    method = "finalize", final_k = 2L, final_model = 1L, n_components = 2L)), "distinct response patterns")
})

test_that("singleton hard projections retain every frozen candidate cluster", {
  for (pipeline in c("KMeans", "PCA_KMeans", "Hierarchical", "Gower_PAM", "HDBSCAN",
      "SOM_KMeans", "SOM_Hierarchical", "SOM_HDBSCAN")) {
    model <- Round17Model(pipeline)
    expected <- grep("^Prob_[0-9]+$", names(suppressMessages(Cluster_ExportProbabilities(model))), value = TRUE)
    projected_data <- model$DataWithClusters[1L, model$vars_used, drop = FALSE]
    options <- if (startsWith(pipeline, "SOM_")) list(benchmark_resamples = 5L) else list()
    projected <- suppressMessages(suppressWarnings(do.call(Cluster_Project, c(list(model, projected_data), options))))
    wide <- suppressMessages(Cluster_ExportProbabilities(projected))
    expect_identical(grep("^Prob_[0-9]+$", names(wide), value = TRUE), expected, info = pipeline)
    expect_identical(attr(wide, "hard_assignments"), TRUE)
    if (wide$Cluster > 0L) expect_equal(sum(unlist(wide[expected])), 1)
  }
})
