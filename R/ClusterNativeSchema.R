#' Find the named metadata slot for a non-SOM pipeline
#' @param object Fitted clustering model.
#' @return Metadata slot name, or NULL for other workflows.
#' @noRd
.ClusterNativeInfo <- function(object) {
  if (!is.null(object$ModelInfo_SOM)) return(NULL)
  slots <- c(Pipeline_MClust = "ModelInfo_MClust", Pipeline_KMeans = "ModelInfo_KMeans",
    Pipeline_PCA_MClust = "ModelInfo_MClust", Pipeline_PCA_KMeans = "ModelInfo_KMeans",
    Pipeline_HDBSCAN = "ModelInfo_HDBSCAN", Pipeline_Gower_PAM = "ModelInfo_GowerPAM",
    Pipeline_LatentClass = "ModelInfo_LatentClass", Pipeline_MCA_MClust = "ModelInfo_MClust",
    Pipeline_Hierarchical = "ModelInfo_Hierarchical")
  found <- intersect(class(object), names(slots))
  if (length(found)) unname(slots[found[1L]]) else NULL
}

#' Annotate native probabilities before held-out fit calibration
#' @param people Row-aligned person table.
#' @param settings Saved probability boundary thresholds.
#' @param distance_var Native distance or uncertainty variable.
#' @param reference Frozen native distance reference.
#' @param training Whether these are training rows (kept for the internal annotation interface).
#' @param probabilistic Whether this workflow has person probabilities.
#' @param input_columns Original input names, retained first and in their order.
#' @return Person table with canonical names, boundary diagnostics and FitClass.
#' @noRd
.ClusterNativePeople <- function(people, settings, distance_var, reference,
    training = FALSE, probabilistic = FALSE, input_columns = character()) {
  if (is.null(people) || !"Cluster" %in% names(people)) return(people)
  mapped <- !is.na(people$Cluster)
  people$Flag_NewGroupMember <- ifelse(mapped, FALSE, NA)
  if (probabilistic) {
    columns <- grep("^Prob_[0-9]+$", names(people), value = TRUE)
    columns <- columns[order(as.integer(sub("Prob_", "", columns, fixed = TRUE)))]
    probability <- as.matrix(people[, columns, drop = FALSE])
    valid <- mapped & rowSums(!is.finite(probability)) == 0L & length(columns) > 0L
    people$Entropy <- people$Margin <- rep(NA_real_, nrow(people))
    if (any(valid)) {
      p <- probability[valid, , drop = FALSE]
      people$Entropy[valid] <- if (ncol(p) > 1L)
        -rowSums(p * log(pmax(p, .Machine$double.eps))) / log(ncol(p)) else 0
      sorted <- t(apply(p, 1L, sort, decreasing = TRUE))
      people$Margin[valid] <- if (ncol(p) > 1L) sorted[, 1L] - sorted[, 2L] else p[, 1L]
    }
    margin <- people$Margin < (settings$boundary_margin_threshold %||% .2)
    entropy <- people$Entropy > (settings$boundary_entropy_threshold %||% .6)
    people$Flag_BoundaryParticipant <- margin | entropy
    people$BoundaryReason <- ifelse(margin & entropy, "both",
      ifelse(margin, "low_margin", ifelse(entropy, "high_entropy", NA_character_)))
  }
  people <- .NativeCalibratedPeople(people, rep(NA_real_, nrow(people)),
    .SOMDistancePolicy(0L, inform = FALSE), probabilistic)
  if (probabilistic && !is.null(people$Uncertainty)) {
    redundant <- isTRUE(all.equal(as.numeric(people$Uncertainty),
      1 - as.numeric(people$MembershipProbability), check.attributes = FALSE,
      tolerance = 1e-12))
    if (!redundant) people$ClassificationUncertainty <- people$Uncertainty
    people$Uncertainty <- NULL
  }
  people$Projection_Fit_Class <- NULL
  people$Cluster <- as.integer(people$Cluster)
  leading <- intersect(c(".row_id", "Cluster", "DistanceFit", "Membership", "FitClass", "MembershipProbability",
    grep("^Prob_[0-9]+$", names(people), value = TRUE), "Entropy", "Margin",
    "Flag_BoundaryParticipant", "BoundaryReason", "NoveltyP", "Flag_Outlier", "Flag_NewGroupMember"), names(people))
  leading <- unique(c(intersect(input_columns, names(people)), leading))
  people <- people[, c(leading, setdiff(names(people), leading)), drop = FALSE]
  rownames(people) <- NULL
  people
}

#' Identify the native fit-distance column
#' @param model Fitted non-SOM pipeline.
#' @return Native distance column name.
#' @noRd
.ClusterNativeDistance <- function(model) {
  slot <- .ClusterNativeInfo(model)
  switch(slot, ModelInfo_MClust = "MahalanobisDistance", ModelInfo_KMeans = "DistanceToCentroid",
    ModelInfo_LatentClass = "Uncertainty", ModelInfo_HDBSCAN = "NearestCoreDistance",
    "DistanceToMedoid")
}

#' Assemble native metadata and person diagnostics at the public boundary
#' @param object Native fitted model.
#' @param input_columns Original input names.
#' @return Canonical model with named metadata and top-level plots.
#' @noRd
.ClusterNativeModel <- function(object, input_columns = character()) {
  slot <- .ClusterNativeInfo(object)
  if (is.null(slot)) return(object)
  info <- object$ModelInfo %||% object[[slot]]
  object[[slot]] <- info
  object$ModelInfo <- NULL
  for (name in grep("^ModelInfo_", names(object), value = TRUE)) {
    object$plots <- utils::modifyList(object[[name]]$plots %||% list(), object$plots %||% list())
    object$plots <- utils::modifyList(object[[name]]$FitDiagnostics$plots %||% list(), object$plots)
    object[[name]]$plots <- object[[name]]$FitDiagnostics$plots <- NULL
  }
  probabilistic <- slot %in% c("ModelInfo_MClust", "ModelInfo_LatentClass")
  object$DataWithClusters <- .ClusterNativePeople(object$DataWithClusters,
    object$Specification$projection, .ClusterNativeDistance(object),
    info$FitDiagnostics$distance_reference, training = TRUE, probabilistic = probabilistic, input_columns = input_columns)
  object$Specification$selected$model_name <- NULL
  if ("Pipeline_PCA_MClust" %in% class(object) || "Pipeline_PCA_KMeans" %in% class(object)) {
    object$Specification$selected <- list(k = info$final_k,
      components = length(object$Specification$preprocessing$PCVariables))
    if (probabilistic) object$Specification$selected$model <- info$final_model
  }
  if ("Pipeline_MCA_MClust" %in% class(object)) object$Specification$selected <- list(
    k = info$final_k, model = info$final_model,
    components = length(object$Specification$preprocessing$MCAVariables))
  object
}

#' Assemble native projection diagnostics and its applicable snapshot rows
#' @param object Compacted native projection.
#' @param model Source fitted model.
#' @param input_columns Original projected input names.
#' @return Canonical native projection without legacy person aliases.
#' @noRd
.ClusterNativeProjection <- function(object, model, input_columns = character()) {
  slot <- .ClusterNativeInfo(model)
  if (is.null(slot)) return(object)
  info <- model[[slot]] %||% model$ModelInfo
  object[[slot]] <- object$ModelInfo %||% info
  object$ModelInfo <- NULL
  object[[slot]]$plots <- object[[slot]]$FitDiagnostics$plots <- NULL
  for (name in intersect(c("ModelInfo_PCA", "ModelInfo_MCA"), names(model))) object[[name]] <- model[[name]]
  object$Specification$projection <- utils::modifyList(model$Specification$projection %||% list(), object$Specification$projection %||% list())
  probabilistic <- slot %in% c("ModelInfo_MClust", "ModelInfo_LatentClass")
  distance_var <- .ClusterNativeDistance(model)
  reference <- info$FitDiagnostics$distance_reference
  object$DataWithClusters <- .ClusterNativePeople(object$DataWithClusters,
    model$Specification$projection, distance_var, reference, probabilistic = probabilistic, input_columns = input_columns)
  people <- object$DataWithClusters
  training_distance <- if (distance_var == "Uncertainty") 1 - model$DataWithClusters$MembershipProbability else
    model$DataWithClusters[[distance_var]]
  distance <- if (distance_var == "Uncertainty") 1 - people$MembershipProbability else people[[distance_var]]
  training_distance <- training_distance[is.finite(training_distance)]
  if (!"DistancePercentileTrain" %in% names(people)) people$DistancePercentileTrain <- vapply(distance,
    function(value) if (is.finite(value) && length(training_distance)) mean(training_distance <= value) else NA_real_, numeric(1))
  object$DataWithClusters <- people
  if (!isTRUE(.NativeCalibrationState$enabled)) return(object)
  calibrated <- .NativeRequireCrossFit(model)
  policy <- .SOMDistancePolicy(sum(is.finite(calibrated$crossfit$Score)),
    object$Specification$projection$unusual_alpha %||% .01,
    object$Specification$projection$outlier_alpha %||% .001)
  score <- .NativeCrossFitScores(model, people, calibrated$score_moments)
  if (any(!is.finite(score[!is.na(people$Cluster)]))) stop("Mapped projected people have unavailable novelty scores.", call. = FALSE)
  p <- .SOMConformalP(score, calibrated$crossfit$Score)
  people <- .NativeCalibratedPeople(people, p, policy, probabilistic)
  object$DataWithClusters <- people
  object$Specification$projection$distance_fit <- policy
  object$ProjectionFit$fit_table <- .ClusterPersonFitTable(people)
  object$ProjectionFit$fit_class <- NULL
  object$ProjectionFit$plots$projection_fit_class_bar <- .ClusterFitClassPlot(people$FitClass)
  object$ProjectionFit$potential_novel_cases <- NULL
  # Native novelty rules identify people, not tested or recurring groups.
  summary <- .ClusterProjectionSnapshot(object, model$DataWithClusters)
  omit <- c("Unusual profiles", "Beyond training", "Candidate new groups", "New-group members", "Cohort verdict",
    paste0("Excess residual contribution ", 1:3))
  if (!probabilistic) omit <- c(omit, "Boundary")
  if (slot != "ModelInfo_MClust") omit <- c(omit, "New-group members")
  summary <- summary[!summary$Metric %in% omit, , drop = FALSE]
  summary$Value[summary$Metric == "Median distance percentile"] <- if (any(is.finite(people$DistancePercentileTrain)))
    sprintf("%.3f", stats::median(people$DistancePercentileTrain, na.rm = TRUE)) else NA_character_
  screen <- .NativeNoveltyScreen(model, people)
  object$DataWithClusters$NoveltyP_InSample <- screen$p
  object$ProjectionFit$summary <- dplyr::bind_rows(summary, screen$summary)
  object
}


#' Preserve rows when no native projection can be mapped
#' @param data Projected inputs.
#' @param model Fitted native model.
#' @param cluster_variable_name Reported assignment column.
#' @return Unmapped projection ready for canonical assembly.
#' @noRd
.ClusterNativeEmpty <- function(data, model, cluster_variable_name) {
  people <- data
  template <- model$DataWithClusters
  diagnostics <- setdiff(names(template), c(model$vars_used, names(data)))
  for (column in diagnostics) people[[column]] <- template[[column]][rep(NA_integer_, nrow(data))]
  people$Cluster <- rep(NA_integer_, nrow(data))
  people[[cluster_variable_name]] <- people$Cluster
  people$Projection_Fit_Class <- rep(NA_character_, nrow(data))
  list(DataWithClusters = people, vars_used = model$vars_used,
    ClusterVariableName = cluster_variable_name, ProjectionFit = list(policy = list(
      unmapped = "No complete projected people; native fit diagnostics unavailable.")),
    Specification = list(), ModelInfo = model[[.ClusterNativeInfo(model)]])
}
