#' Identify p-value colour columns without classifying probabilities by value
#' @param column One column name.
#' @return Whether the name identifies a raw or adjusted p-value.
#' @noRd
.ClusterPValueColumn <- function(column) {
  name <- tolower(gsub("[^a-zA-Z0-9]", "", column))
  name %in% c("p", "pval", "padj", "adjustedp", "noveltyp", "noveltyq") |
    grepl("pvalue|pval$", name)
}

#' PascalCase diagnostic columns, retaining identifiers and residual names
#' @param table Diagnostic data frame.
#' @param identifiers User identifier columns to retain verbatim.
#' @return The same values with PascalCase diagnostic column names.
#' @noRd
.ClusterDiagnosticNames <- function(table, identifiers = character()) {
  if (!is.data.frame(table)) return(table)
  person <- "Cluster" %in% names(table) && any(c(".row_id", "SOM_Node", "MembershipProbability", "Projection_Fit_Class") %in% names(table))
  if (person) return(table)
  Pascal <- function(name) {
    if (name %in% c(".row_id", identifiers) || grepl("^(Resid_|NodeProb_|SoftProb_|Flag_)", name)) return(name)
    if (!grepl("_|^[a-z]", name)) return(name)
    pieces <- strsplit(name, "_", fixed = TRUE)[[1L]]
    paste0(vapply(pieces, function(piece) {
      if (tolower(piece) %in% c("n", "id", "sd", "ari", "ahp", "p", "q")) toupper(piece) else
        paste0(toupper(substr(piece, 1, 1)), substring(piece, 2))
    }, character(1)), collapse = "")
  }
  names(table) <- vapply(names(table), Pascal, character(1))
  table
}

#' Normalize observed count columns, not expectations, shares or mean counts
#' @param object A table or nested public diagnostic list.
#' @param user_columns Original variables and user identifiers, never coerced.
#' @return Diagnostics with integer observed counts and generated node indices.
#' @noRd
.ClusterIntegerCounts <- function(object, user_columns = character()) {
  if (is.data.frame(object)) {
    person <- "Cluster" %in% names(object) && any(c(".row_id", "SOM_Node", "MembershipProbability", "Projection_Fit_Class") %in% names(object))
    columns <- if (person) c("SOM_Node", "NodeN", "model_number", "classes_number") else c(
      "n", "N", "OutOf", "Model", "Nodes", "Side", "NodeID", "NodeN", "SOM_Node", "Classes", "ParticipantClasses",
      "MinClusterN", "MinParticipantN", "MinProfileParticipantN", "MixtureNodes", "MixtureParameters",
      "parameters", "EffectiveSampleSize", "WeightedParameterCount", "Participants", "ReferenceParticipants",
      "RefitParticipants", "ParticipantsCompared", "TrainingN", "ProjectedN", "ReferenceN", "UnusualN",
      "TrainingUnusualN", "CandidateN", "MemberN", "RecurringCandidateN", "RecurringMemberN", "Group",
      "NScreens", "SuccessfulRefits", "SuccessfulReplicates", "Replicate", "Fold", "MinPts", "Count", "n_training", "n_missing",
      "TopK", "RecommendationRank", "MinProfileNodeN", "MaxProfileNodeN", "ParticipantN",
      "RetainedParticipants", "BoundaryParticipants", "NodeProfileParticipantN", "SOMNodeCount", "GridDesignK", "classes_number", "model_number", "ClassesNumber", "ModelNumber",
      "n_warnings", "n_rows_original", "n_complete_rows", "n_excluded_rows", "n_som_nodes", "n_lpa_variables_original",
      "n_lpa_variables_used", "n_lpa_nodes_used", "n_below_training_min", "n_above_training_max", "n_out_of_range",
      "NBelowTrainingMin", "NAboveTrainingMax", "NOutOfRange", "min", "max")
    # min/max may be measurements, never inferred as counts.
    columns <- setdiff(columns, c("min", "max", user_columns))
    for (column in intersect(columns, names(object))) {
      values <- object[[column]]
      if (!is.numeric(values) || is.integer(values)) next
      finite <- values[!is.na(values)]
      if (any(!is.finite(finite)) || any(abs(finite - round(finite)) > 1e-7) ||
          any(abs(finite) > .Machine$integer.max)) stop("Invalid observed integer count: ", column, call. = FALSE)
      label <- attr(values, "label", exact = TRUE)
      object[[column]] <- as.integer(round(values))
      if (!is.null(label)) attr(object[[column]], "label") <- label
    }
    return(object)
  }
  if (!is.list(object) || inherits(object, c("ggplot", "ggplot2::ggplot", "plotly", "htmlwidget",
      "Mclust", "tidyLPA", "WeightedSOMMclust", "kohonen", "somgrid", "hclust", "kmeans", "prcomp", "ZScoreObj"))) return(object)
  for (name in names(object)) object[name] <- list(.ClusterIntegerCounts(object[[name]], user_columns))
  object
}

#' Restore private training aliases and row keys at an internal entry point
#' @param object A fitted clustering model.
#' @return A working copy; the public person table remains compact.
#' @noRd
.ClusterWorkingModel <- function(object) {
  if (is.null(object$ModelInfo_SOM)) {
    slot <- .ClusterNativeInfo(object)
    if (!is.null(slot)) {
      object$ModelInfo <- object[[slot]] %||% object$ModelInfo
      object$ModelInfo$plots <- object$plots
      if (!is.null(object$DataWithClusters$MembershipProbability))
        object$DataWithClusters$Uncertainty <- 1 - object$DataWithClusters$MembershipProbability
    }
    return(object)
  }
  people <- object$DataWithClusters
  if (is.null(people[[".row_id"]])) {
    keys <- object$ModelInfo_SOM$ProjectionReference$crossfit$distances$.row_id
    people$.row_id <- if (length(keys) == nrow(people)) keys else seq_len(nrow(people))
  }
  if (!is.null(people$SOM_Distance_CrossFit)) people$SOM_Distance <- people$SOM_Distance_CrossFit
  object$DataWithClusters <- people
  if (is.null(object$Specification$variable_labels)) {
    labels <- stats::setNames(vapply(object$vars_used, function(variable)
      .ClusterVariableLabel(people, variable), character(1)), object$vars_used)
    reference <- object$ModelInfo_SOM$ProjectionReference$crossfit$variable_contribution
    if (!is.null(reference$Label)) {
      recovered <- reference$Label[match(names(labels), reference$Variable)]
      keep <- !is.na(recovered) & recovered != names(labels)
      labels[keep] <- recovered[keep]
    }
    object$Specification$variable_labels <- labels
  }
  object
}

#' Add the frozen training label of each person's top distance contributor
#' @param people Person table.
#' @param labels Named training variable labels.
#' @return Person table with Top_Distance_Label and reset row names.
#' @noRd
.ClusterPersonLabels <- function(people, labels) {
  if ("Top_Distance_Variable" %in% names(people)) {
    variable <- people$Top_Distance_Variable
    label <- unname(labels[variable])
    label[is.na(label) & !is.na(variable)] <- variable[is.na(label) & !is.na(variable)]
    people$Top_Distance_Label <- label
  }
  rownames(people) <- NULL
  people
}

#' Keep one explicitly named copy of SOM mixture table diagnostics
#' @param table SOM mixture candidate table.
#' @return Table with canonical counts and no duplicated backend diagnostics.
#' @noRd
.ClusterMixtureTable <- function(table) {
  if (is.null(table)) return(table)
  for (column in c("parameters", "n", "prob_min", "prob_max", "WeightedParameterCount")) table[[column]] <- NULL
  if ("n_min" %in% names(table)) names(table)[names(table) == "n_min"] <- "MinNodeClusterShare"
  if ("n_max" %in% names(table)) names(table)[names(table) == "n_max"] <- "MaxNodeClusterShare"
  .ClusterIntegerCounts(table)
}
