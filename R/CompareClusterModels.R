#' Compare fitted clustering models and projected cohorts in separate tables
#'
#' @description Compare cluster sizes and fit across training models. Review projected
#' cohorts separately to see how well new participants match the training
#' groups.
#'
#' @param ... Uniquely named fitted CreateClusterModel_* models or Cluster_Project
#'   results. Rows retain the supplied order; no user-side list is required.
#' @param reference Optional fitted reference model for adjusted Rand index
#'   (ARI) comparisons. NULL leaves ARI unavailable; projections never get ARI.
#' @param match Alignment mode: auto (default) uses unique explicit IDs when
#'   both fits have them, otherwise equal-N row order. row forces equal-N row
#'   order even across different variable sets. Invalid/conflicting explicit
#'   IDs in auto mode make ARI unavailable, rather than falling back silently.
#' @return A ClusterModelComparison list with fitted and projected tibbles.
#'   fitted has Model, N, Clusters and ARI. projected has Model, N, Clusters,
#'   Typical, Unusual, Outlier, Clear, Uncertain, NotAssessed and TopDriftVariable.
#'   Counts are integer; Clusters lists sizes in numbered order, noise 0 first.
#'   All-NA columns are dropped. Empty tables retain Model/N/Clusters schema.
#'   attr(result, "notes") contains aggregated matching methods and exceptional
#'   noise/exclusion/unavailable-ARI notes; print() displays both tables; notes remain available via attr().
#' @details An explicit fitted reference is required for ARI; reference = NULL
#'   omits an all-NA ARI column. Projections never receive ARI. Matching compares
#'   jointly assigned people, including noise 0 as a reported label. Row order
#'   assumes identity and is identified in the footnotes. Different person counts,
#'   invalid explicit IDs, or fewer than two joint assignments give NA ARI.
#'   Missing assignments are excluded; identical degenerate partitions have ARI 1.
#'   N includes incomplete rows. Projection counts omit unavailable values;
#'   TopDriftVariable is the largest positive excess contribution label (or name).
#'   No positive excess gives NA. The function does not refit or recommend models.
#'
#' @references
#' `mclust::adjustedRandIndex()` compares the two sets of cluster
#' assignments.
#'
#' Scrucca L, Fraley C, Murphy TB, Raftery AE (2023). Model-Based
#' Clustering, Classification, and Density Estimation Using mclust in R.
#' Chapman and Hall/CRC. ISBN 978-1032234953. \doi{10.1201/9781003277965}
#'
#' @export
#' @seealso [Cluster_CompareStructure()],
#'   [Cluster_ModelSelectionTable()],
#'   [Cluster_PlotFitReview()]
Cluster_CompareModels <- function(..., reference = NULL, match = c("auto", "row")) {
  match <- match.arg(match)
  models <- list(...)
  labels <- names(models)
  if (!length(models) || is.null(labels) || anyNA(labels) || any(!nzchar(trimws(labels))) || anyDuplicated(labels))
    stop("Supply one or more uniquely named models or projections.", call. = FALSE)
  Type <- function(object) {
    if (!is.list(object) || !is.data.frame(object$DataWithClusters) ||
        !"Cluster" %in% names(object$DataWithClusters)) stop("Each input must be a fitted clustering model or projection result.", call. = FALSE)
    if (any(grepl("^Project_", class(object)))) return("projection")
    if (any(grepl("^Pipeline_", class(object)))) return("fitted")
    stop("Each input must be a fitted clustering model or projection result.", call. = FALSE)
  }
  if (!is.null(reference) && Type(reference) != "fitted") stop("reference must be a fitted model.", call. = FALSE)
  df_All <- dplyr::bind_rows(lapply(seq_along(models), function(i) {
    object <- models[[i]]
    type <- Type(object)
    people <- object$DataWithClusters
    clusters <- sort(unique(people$Cluster[!is.na(people$Cluster)]))
    counts <- vapply(clusters, function(cluster) sum(people$Cluster == cluster, na.rm = TRUE), integer(1))
    note <- if (0L %in% clusters) "Cluster sizes include noise 0 first; ARI treats it as a reported label." else character()
    ari <- NA_real_
    if (type == "fitted") {
      comparison <- if (is.null(reference)) list(ari = NA_real_, note = "ARI unavailable: no reference supplied.") else
        .ClusterComparisonARI(object, reference, match)
      ari <- comparison$ari
      note <- c(note, comparison$note)
    }
    Count <- function(column, level) {
      if (type != "projection" || !column %in% names(people)) return(NA_integer_)
      as.integer(sum(people[[column]] == level, na.rm = TRUE))
    }
    drift <- object$ProjectionFit$variable_drift
    top <- NA_character_
    if (type == "projection" && !is.null(drift) && nrow(drift)) {
      excess <- drift[["ExcessSqResidual"]]
      shares <- drift[["ShareOfExcess"]]
      positive <- !is.null(excess) && any(is.finite(excess)) && sum(excess[is.finite(excess)]) > 0
      if (positive && !is.null(shares) && any(is.finite(shares) & shares > 0)) {
        index <- which.max(replace(shares, !is.finite(shares), -Inf))
        top <- if (!is.null(drift[["Label"]]) && !is.na(drift[["Label"]][index]) && nzchar(drift[["Label"]][index])) drift[["Label"]][index] else drift[["Variable"]][index]
      }
    }
    tibble::tibble(Model = labels[i], Type = type, N = as.integer(nrow(people)),
      Clusters = if (length(counts)) paste(counts, collapse = " / ") else NA_character_, ARI = ari,
      DistanceTypicalN = Count("DistanceFit", "Typical"), DistanceUnusualN = Count("DistanceFit", "Unusual"),
      DistanceOutlierN = Count("DistanceFit", "Outlier"), MembershipClearN = Count("Membership", "Clear"),
      MembershipUncertainN = Count("Membership", "Uncertain"), MembershipNotAssessedN = Count("Membership", "Not assessed"),
      TopDriftVariable = top, Note = if (length(note)) paste(note, collapse = " ") else NA_character_)
  }))
  notes <- character()
  fitted_rows <- df_All$Type == "fitted"
  if (any(fitted_rows)) notes <- c(notes, if (is.null(reference)) "ARI omitted: no reference supplied." else
    paste0("ARI matching: ", if (match == "row") "equal-N row order forced." else "explicit IDs where available; otherwise equal-N row order assumed."))
  for (i in seq_len(nrow(df_All))) {
    note <- df_All$Note[i]
    if (is.na(note)) next
    exceptional <- grepl("noise 0|ARI unavailable|[1-9][0-9]* excluded", note)
    if (exceptional && !grepl("no reference supplied", note)) notes <- c(notes, paste0(df_All$Model[i], ": ", note))
  }
  DropNA <- function(table) {
    if (!nrow(table)) return(table[, intersect(c("Model", "N", "Clusters"), names(table)), drop = FALSE])
    table[, !vapply(table, function(column) all(is.na(column)), logical(1)), drop = FALSE]
  }
  fitted <- df_All[fitted_rows, c("Model", "N", "Clusters", "ARI"), drop = FALSE]
  projected <- df_All[!fitted_rows, c("Model", "N", "Clusters", "DistanceTypicalN", "DistanceUnusualN", "DistanceOutlierN",
    "MembershipClearN", "MembershipUncertainN", "MembershipNotAssessedN", "TopDriftVariable"), drop = FALSE]
  names(projected)[base::match(c("DistanceTypicalN", "DistanceUnusualN", "DistanceOutlierN", "MembershipClearN", "MembershipUncertainN", "MembershipNotAssessedN"), names(projected))] <-
    c("Typical", "Unusual", "Outlier", "Clear", "Uncertain", "NotAssessed")
  structure(list(fitted = DropNA(fitted), projected = DropNA(projected)),
    class = c("ClusterModelComparison", "list"), notes = unique(notes))
}

#' Compare partitions only after establishing person identity
#' @param object,reference Fitted clustering models.
#' @param match Auto ID/row matching, or explicitly forced row matching.
#' @return List with ari and note explaining alignment and excluded assignments.
#' @noRd
.ClusterComparisonARI <- function(object, reference, match = "auto") {
  if (!requireNamespace("mclust", quietly = TRUE)) stop("Package 'mclust' is required to compute ARI.", call. = FALSE)
  people <- object$DataWithClusters
  training <- reference$DataWithClusters
  Unavailable <- function(reason) list(ari = NA_real_, note = paste0("ARI unavailable: ", reason))
  if (nrow(people) != nrow(training)) return(Unavailable("different person counts."))
  id <- object$id_var
  reference_id <- reference$id_var
  if (match == "auto" && length(id) == 1L && length(reference_id) == 1L && id %in% names(people) && reference_id %in% names(training)) {
    keys <- as.character(people[[id]])
    reference_keys <- as.character(training[[reference_id]])
    if (anyNA(keys) || anyNA(reference_keys) || any(!nzchar(keys)) || any(!nzchar(reference_keys)) ||
        anyDuplicated(keys) || anyDuplicated(reference_keys)) return(Unavailable("explicit identifiers are missing or duplicated."))
    if (!setequal(keys, reference_keys)) return(Unavailable("explicit identifier sets differ."))
    order <- base::match(keys, reference_keys)
    alignment <- "matched explicit identifiers"
  } else {
    order <- seq_len(nrow(people))
    alignment <- if (match == "row") "row order explicitly requested" else "row order assumed (equal N)"
  }
  left <- people$Cluster
  right <- training$Cluster[order]
  valid <- !is.na(left) & !is.na(right)
  if (sum(valid) < 2L) return(Unavailable("fewer than two jointly assigned people."))
  ari <- mclust::adjustedRandIndex(left[valid], right[valid])
  if (!is.finite(ari) && length(unique(left[valid])) == 1L && length(unique(right[valid])) == 1L) ari <- 1
  list(ari = ari, note = paste0("ARI: ", alignment, "; ", sum(valid), " jointly assigned people compared, ",
    sum(!valid), " excluded."))
}


#' Print the fitted and projected comparison tables
#'
#' @description Display the training and projection summaries returned by
#' [Cluster_CompareModels()].
#' @param x A ClusterModelComparison result.
#' @param ... Arguments passed to tibble printing.
#' @return x invisibly. Both tables are printed; matching/noise notes remain in the notes attribute.
#' @export
#' @seealso [Cluster_CompareModels()],
#'   [Cluster_CompareStructure()],
#'   [Cluster_ModelSelectionTable()]
print.ClusterModelComparison <- function(x, ...) {
  cat("Fitted models\n")
  print(x$fitted, ...)
  cat("\nProjected cohorts\n")
  print(x$projected, ...)
  invisible(x)
}
