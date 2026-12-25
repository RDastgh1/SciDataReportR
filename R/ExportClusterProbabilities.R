#' Export person-level cluster membership weights
#'
#' @description Extract the membership weights for each participant and cluster. For a
#' hard assignment, the assigned cluster gets 1 and the others get 0.
#'
#' @param object A fitted SciDataReportR clustering model or Cluster_Project result.
#' @param format wide (default) returns one row per input person; long returns
#'   one row per mapped person and candidate cluster, in person/cluster order.
#' @param include Optional columns: id (the saved id_var, otherwise .row_id),
#'   cluster (the assigned Cluster in wide format), and fit (Membership,
#'   DistanceFit, NoveltyP, FitClass, when available, in either format).
#'   Long format always includes candidate Cluster, Probability and Assigned.
#' @return A tibble. Wide has Prob_1, ..., Prob_k and MembershipProbability
#'   (the person-level probability of the reported Cluster);
#'   SOM mixture weights come from `SoftProb_*`, native mixture/class weights
#'   from `Prob_*`. Long has integer candidate Cluster, Probability and logical
#'   Assigned. Unmapped people have NA weights in wide and no long rows.
#'   Noise has assigned Cluster 0 and NA weights; long represents each noise
#'   person by one Cluster 0, Probability NA, Assigned TRUE row. All defined
#'   probability rows sum to one within 1e-8; malformed weights error.
#'   Probability columns have labels and the identifier retains its label.
#'   attr(result, "hard_assignments") identifies one-hot hard-method exports;
#'   attr(result, "unmapped_n") counts unmapped people. Both cases message.
#' @details Hard k-means, hierarchical, HDBSCAN and Gower + PAM workflows,
#'   including their SOM variants, export 1 for the assigned cluster and 0 for
#'   the others, not uncertainty estimates. A SOM + Mclust fit with hard
#'   assignment still exports its person-level SoftProb_* values. Every saved
#'   cluster is retained even if absent from a projected cohort. No model or
#'   projection values are modified. Missing optional fit columns are omitted.
#' @section Weighting by membership:
#' Join outcomes and predictors by identifier before fitting. For example,
#'   \code{lm(outcome ~ predictor, data = subset(df_Weights, Cluster == 1), weights = Probability)}.
#' Here df_Weights is the long export joined to those variables. Posterior
#' weighting does not itself account for estimation or classification uncertainty.
#' @export
#' @seealso [Cluster_PlotMembershipNovelty()],
#'   [Cluster_PlotNoveltyCalibration()],
#'   [Cluster_Project()]
Cluster_ExportProbabilities <- function(object, format = c("wide", "long"),
    include = c("id", "cluster", "fit")) {
  format <- match.arg(format)
  if (!is.character(include) || anyNA(include) || any(!include %in% c("id", "cluster", "fit")))
    stop("include must contain only id, cluster and fit.", call. = FALSE)
  people <- object$DataWithClusters
  if (!is.data.frame(people) || !"Cluster" %in% names(people) ||
      !any(grepl("^(Pipeline_|Project_)", class(object))))
    stop("object must be a fitted clustering model or Cluster_Project result.", call. = FALSE)
  parameters <- object$ProjectionParameters
  som <- if (!is.null(parameters)) parameters$som else !is.null(object$ModelInfo_SOM)
  probabilistic <- if (!is.null(parameters)) parameters$probabilistic else if (som) .SOMAssessesMembership(object) else
    !is.null(object$ModelInfo_MClust) || !is.null(object$ModelInfo_LatentClass)
  prefix <- if (som) "SoftProb_" else "Prob_"
  columns <- grep(paste0("^", prefix, "[0-9]+$"), names(people), value = TRUE)
  assigned <- as.integer(as.character(people$Cluster))
  mapped <- !is.na(assigned)
  noise <- mapped & assigned == 0L
  if (probabilistic) {
    if (!length(columns)) stop("Person-level probability columns are unavailable.", call. = FALSE)
    clusters <- as.integer(sub(prefix, "", columns, fixed = TRUE))
    ord <- order(clusters)
    clusters <- clusters[ord]
    probability <- as.matrix(people[, columns[ord], drop = FALSE])
  } else {
    info <- object$ModelInfo_HDBSCAN
    k <- object$Specification$selected$k %||% object$ModelInfo_KMeans$final_k %||%
      object$ModelInfo_Hierarchical$final_k %||% object$ModelInfo_GowerPAM$final_k %||% 0L
    clusters <- sort(unique(as.integer(c(parameters$clusters, seq_len(k), assigned[mapped],
      info$core_clusters, info$node_cluster, info$hdbscan_model$cluster))))
    clusters <- clusters[!is.na(clusters) & clusters > 0L]
    probability <- outer(assigned, clusters, `==`) * 1
    message("Hard assignments: exported weights are 1/0, not membership uncertainty estimates.")
  }
  probability[!mapped | noise, ] <- NA_real_
  defined <- mapped & !noise
  if (any(defined) && (!ncol(probability) || any(!is.finite(probability[defined, , drop = FALSE])) ||
      any(probability[defined, , drop = FALSE] < 0 | probability[defined, , drop = FALSE] > 1) ||
      any(abs(rowSums(probability[defined, , drop = FALSE]) - 1) > 1e-8)))
    stop("Defined person-level probabilities must be finite, in [0, 1], and sum to 1 within 1e-8.", call. = FALSE)
  unmapped_n <- as.integer(sum(!mapped))
  if (unmapped_n) message(unmapped_n, " unmapped people: NA probabilities in wide format; omitted from long format.")
  id <- object$id_var %||% ".row_id"
  if (length(id) != 1L || !id %in% names(people)) {
    if (id != ".row_id") stop("The saved identifier is unavailable in DataWithClusters.", call. = FALSE)
    identifier <- seq_len(nrow(people))
  } else identifier <- people[[id]]
  fit <- if ("fit" %in% include) intersect(c("Membership", "DistanceFit", "NoveltyP", "FitClass"), names(people)) else character()
  if (format == "wide") {
    result <- tibble::tibble(.rows = nrow(people))
    if ("id" %in% include) result[[id]] <- identifier
    if ("cluster" %in% include) result$Cluster <- assigned
    for (j in seq_along(clusters)) {
      values <- probability[, j]
      attr(values, "label") <- paste("Probability of cluster", clusters[j])
      result[[paste0("Prob_", clusters[j])]] <- values
    }
    result$MembershipProbability <- if (probabilistic)
      probability[cbind(seq_len(nrow(people)), match(assigned, clusters))] else ifelse(defined, 1, NA_real_)
    result$MembershipProbability[!defined] <- NA_real_
    for (column in fit) result[[column]] <- people[[column]]
  } else {
    # Noise is an explicit label, but never receives a weight for a phenotype.
    rows <- rep(which(defined), each = length(clusters))
    candidate <- rep(clusters, times = sum(defined))
    values <- as.vector(t(probability[defined, , drop = FALSE]))
    rows <- c(rows, which(noise))
    candidate <- c(candidate, rep(0L, sum(noise)))
    values <- c(values, rep(NA_real_, sum(noise)))
    order <- order(rows, candidate)
    rows <- rows[order]
    result <- tibble::tibble(Cluster = candidate[order], Probability = values[order],
      Assigned = candidate[order] == assigned[rows])
    attr(result$Probability, "label") <- "Probability of candidate cluster"
    if ("id" %in% include) {
      id_values <- identifier[rows]
      attr(id_values, "label") <- attr(identifier, "label", exact = TRUE)
      result[[id]] <- id_values
      result <- result[, c(id, setdiff(names(result), id)), drop = FALSE]
    }
    for (column in fit) result[[column]] <- people[[column]][rows]
  }
  attr(result, "hard_assignments") <- !probabilistic
  attr(result, "unmapped_n") <- unmapped_n
  result
}
