EmbeddedTestData <- function(cohort = "Training", variables = paste0("Var", 1:3)) {
  data("SimulatedPhenotypeData", package = "SciDataReportR", envir = environment())
  SimulatedPhenotypeData[SimulatedPhenotypeData$Cohort == cohort, variables, drop = FALSE]
}

EmbeddedAB <- function(cohort = "Training") {
  df_Data <- EmbeddedTestData(cohort, c("Var1", "Var2"))
  names(df_Data) <- c("A", "B")
  df_Data
}

.ProjectionTestModels <- new.env(parent = emptyenv())

ProjectionTestModel <- function(assignment = "soft") {
  skip_if_not_installed("kohonen")
  skip_if_not_installed("aweSOM")
  skip_if_not_installed("tidyLPA")
  # Projection tests reuse training; constructor tests still fit their own models.
  # Store serialized models so each caller gets independent mutable objects.
  key <- match.arg(assignment, c("soft", "hard"))
  if (!is.null(.ProjectionTestModels[[key]])) {
    return(unserialize(.ProjectionTestModels[[key]]))
  }
  df_Training <- EmbeddedTestData()
  model <- suppressWarnings(suppressMessages(CreateClusterModel_SOM_MClust(
    df_Training, names(df_Training), method = "finalize", final_model = 1,
    model_min_nodes_per_parameter = 1, final_k = 4,
    som_xdim = 5, som_ydim = 5, assignment = assignment, Relabel = FALSE,
    mixture_control = list(mixture_bootstrap_n = 0))))
  .ProjectionTestModels[[key]] <- serialize(model, NULL)
  unserialize(.ProjectionTestModels[[key]])
}

# Reuse a frozen map, mixture and cross-fit reference; change diagnostics only.
ReassignProjectionTestModel <- function(model, soft_n_nodes = 3L,
    soft_kernel = "inverse", assignment = "soft") {
  settings <- .SOMProjectionSettings(model)
  settings$soft_n_nodes <- soft_n_nodes
  settings$soft_kernel <- soft_kernel
  settings$assignment <- assignment
  if (soft_kernel == "gaussian" && is.null(settings$soft_bandwidth)) {
    settings$soft_bandwidth <- stats::median(model$DataWithClusters$SOM_Distance_Training, na.rm = TRUE)
    if (settings$soft_bandwidth <= 0) settings$soft_bandwidth <- 1
  }
  df_Individual <- model$DataWithClusters
  complete <- which(!is.na(df_Individual$SOM_Node))
  zmat <- as.matrix(model$ZScoreObject$ZScores)[complete, , drop = FALSE]
  soft <- .SOMSoftProjection(zmat, model$ModelInfo_SOM$som_codes, model$ModelFit$node,
    n_nodes = soft_n_nodes, soft_kernel = soft_kernel, soft_bandwidth = settings$soft_bandwidth,
    margin_threshold = settings$boundary_margin_threshold, entropy_threshold = settings$boundary_entropy_threshold)
  df_Individual$Cluster_Soft[complete] <- soft$cluster
  df_Individual$SoftEntropy[complete] <- soft$entropy
  df_Individual$SoftMargin[complete] <- soft$margin
  df_Individual$Flag_BoundaryParticipant[complete] <- soft$boundary
  df_Individual$BoundaryReason[complete] <- soft$reason
  for (j in seq_len(ncol(soft$probability))) df_Individual[[paste0("SoftProb_", j)]][complete] <- soft$probability[, j]
  df_Individual$Cluster <- if (assignment == "soft") df_Individual$Cluster_Soft else df_Individual$Cluster_Hard
  df_Individual$MembershipProbability <- if (assignment == "soft") {
    apply(as.matrix(df_Individual[grep("^SoftProb_", names(df_Individual))]), 1, max)
  } else df_Individual$NodeProbMax
  df_Individual <- .SOMReportedProbability(df_Individual, assignment)
  df_Individual$Flag_NodeDisagreement <- df_Individual$Cluster != df_Individual$NodeCluster
  df_Individual$FitClass <- .SOMFitClass(!is.na(df_Individual$SOM_Distance_CrossFit), df_Individual$Flag_Outlier,
    boundary = df_Individual$Flag_BoundaryParticipant)
  model$Specification$projection <- settings
  model$DataWithClusters <- df_Individual
  model$DataWithClusters <- df_Individual
  model$ModelInfo_SOM$SOMFit$dist_by_cluster <- .SOMDistanceSummary(df_Individual)$by_cluster
  model$ModelInfo_SOM$ProjectionReference$cluster_profiles <- lapply(
    split(seq_len(nrow(zmat)), df_Individual$Cluster[complete]), function(idx) colMeans(zmat[idx, , drop = FALSE]))
  tables <- .SOMBoundaryTables(df_Individual, settings$boundary_margin_threshold, settings$boundary_entropy_threshold)
  model$ModelFit$boundary_summary <- tables$boundary_summary
  model$ModelFit$boundary_threshold_grid <- tables$boundary_threshold_grid
  for (column in intersect(names(df_Individual), names(model$DataWithClusters))) {
    if (column != ".row_id") model$DataWithClusters[[column]] <- df_Individual[[column]]
  }
  model
}


ClusterTestInfo <- function(object) {
  slot <- SciDataReportR:::.ClusterNativeInfo(object)
  object[[if (is.null(slot)) "ModelInfo" else slot]]
}
