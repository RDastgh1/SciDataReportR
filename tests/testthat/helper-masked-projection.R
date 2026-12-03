MaskedTestPipelines <- c("MClust", "KMeans", "Hierarchical", "HDBSCAN", "PCA_MClust",
  "PCA_KMeans", "Gower_PAM", "LatentClass", "MCA_MClust", "SOM_MClust", "SOM_KMeans",
  "SOM_Hierarchical", "SOM_HDBSCAN")

.MaskedTestModels <- new.env(parent = emptyenv())

MaskedTestInputs <- function(pipeline, cohort = "Training") {
  variables <- if (pipeline %in% c("LatentClass", "MCA_MClust")) paste0("CatVar", 1:3) else paste0("Var", 1:6)
  EmbeddedTestData(cohort, variables)
}

MaskedTestModel <- function(pipeline, rounded = FALSE) {
  key <- paste0(pipeline, if (rounded) "_rounded" else "")
  if (!is.null(.MaskedTestModels[[key]])) return(.MaskedTestModels[[key]])
  df_Training <- MaskedTestInputs(pipeline)
  if (rounded) for (v in names(df_Training)) if (is.numeric(df_Training[[v]])) df_Training[[v]] <- round(df_Training[[v]], 1L)
  args <- list(data = df_Training, variables = names(df_Training), method = "finalize", seed = 23492L)
  if (grepl("HDBSCAN", pipeline)) {
    args$final_minPts <- 4L
    args$final_cluster_selection_epsilon <- 0
  } else args$final_k <- 4L
  if (grepl("MClust", pipeline)) args$final_model <- 1L
  if (grepl("PCA_|MCA_", pipeline)) args$components <- 2L
  if (pipeline == "LatentClass") args$nrep <- 2L
  if (grepl("^SOM", pipeline)) {
    args$som_xdim <- 5L
    args$som_ydim <- 5L
    args$som_epochs <- 20L
    if (pipeline == "SOM_MClust") args$model_min_nodes_per_parameter <- 1
  }
  .MaskedTestModels[[key]] <- suppressWarnings(suppressMessages(do.call(
    get(paste0("CreateClusterModel_", pipeline)), args)))
  .MaskedTestModels[[key]]
}

MaskedTestProject <- function(model, data, ...) {
  args <- list(object = model, data = data, ...)
  pipeline <- .ClusterProjectionParameters(model)$pipeline
  if (identical(pipeline, "Pipeline_SOM_MClust")) args$structure_test <- FALSE
  suppressWarnings(suppressMessages(do.call(ProjectCluster, args)))
}

CheckNoTrainingRows <- function(object, training_n, projected = FALSE, path = "model") {
  expect_false(inherits(object, c("ggplot", "ggplot2::ggplot", "htmlwidget")) && !projected, info = path)
  if (is.environment(object) || is.function(object)) return(invisible(NULL))
  # Medoid/core coordinates are the explicitly documented individual-profile
  # exception. New-cohort rows and their diagnostic graphics are permitted.
  if (projected && grepl("(cores|core_clusters|medoids)$", path)) return(invisible(NULL))
  if (is.matrix(object) || is.data.frame(object)) expect_false(nrow(object) == training_n, info = path)
  else if (is.atomic(object)) expect_false(length(object) == training_n, info = path)
  if (is.list(object) && !inherits(object, c("ggplot", "ggplot2::ggplot", "htmlwidget"))) {
    forbidden <- c("ZScores", "DataWithZ", "unit.classif", "distances")
    if (!projected) forbidden <- c(forbidden, "DataWithClusters")
    expect_false(any(names(object) %in% forbidden), info = path)
    for (name in names(object)) CheckNoTrainingRows(object[[name]], training_n, projected, paste(path, name, sep = "$"))
  }
  invisible(NULL)
}

