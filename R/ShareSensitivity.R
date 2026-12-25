.ClusterShareSensitivity <- function(model, exported) {
  before <- .ClusterProjectionParameters(model)
  after <- .ClusterProjectionParameters(exported)
  reference <- .ClusterBaseReference(model)
  Summarize <- function(data) {
    original <- .WithClusterSeed(before$seed %||% 23492L, .ClusterParameterScore(before, data))
    shrunk <- .WithClusterSeed(before$seed %||% 23492L, .ClusterParameterScore(after, data))
    valid <- !is.na(original$cluster) & !is.na(shrunk$cluster)
    recovery <- .ClusterRecovery(original$cluster, shrunk$cluster, shrunk$boundary, original$boundary,
      character(), before$labels)
    p_before <- .ClusterReferenceP(.ClusterMaskedScores(original, reference$moments), reference$reference)
    p_common <- .ClusterReferenceP(.ClusterMaskedScores(shrunk, reference$moments), reference$reference)
    exported_reference <- exported$ProjectionReference
    p_after <- .ClusterReferenceP(.ClusterMaskedScores(shrunk, exported_reference$moments), exported_reference$reference)
    common <- abs(p_common - p_before)
    shifts <- abs(p_after - p_before)
    finite <- shifts[is.finite(shifts)]
    changed <- if (any(valid)) mean(original$cluster[valid] != shrunk$cluster[valid]) else NA_real_
    boundary_valid <- !is.na(original$boundary) & !is.na(shrunk$boundary)
    nodes <- if (before$som) which(rowSums(abs(before$codes - after$codes)) > 0) else integer()
    by_node <- dplyr::bind_rows(lapply(nodes, function(j) {
      rows <- valid & original$node == j
      tibble::tibble(Node = as.integer(j), N = as.integer(sum(rows)),
        ChangingClusterPct = if (any(rows)) 100 * mean(original$cluster[rows] != shrunk$cluster[rows]) else NA_real_)
    }))
    list(summary = tibble::tibble(N = as.integer(sum(valid)), Agreement = 1 - changed,
      AgreementPct = 100 * (1 - changed), MeanARI = recovery$overall$MeanARI,
      BoundaryChangedPct = if (any(boundary_valid)) 100 * mean(original$boundary[boundary_valid] != shrunk$boundary[boundary_valid]) else NA_real_,
      NoveltyShiftMedian = if (length(finite)) stats::median(finite) else NA_real_,
      NoveltyShiftP95 = if (length(finite)) unname(stats::quantile(finite, .95)) else NA_real_,
      NoveltyShiftMax = if (length(finite)) max(finite) else NA_real_,
      NoveltyTailChangePct = 100 * (mean(p_after <= .01, na.rm = TRUE) - mean(p_before <= .01, na.rm = TRUE)),
      CommonNoveltyShiftMedian = stats::median(common, na.rm = TRUE),
      CommonNoveltyShiftP95 = unname(stats::quantile(common, .95, na.rm = TRUE)),
      CommonNoveltyShiftMax = max(common, na.rm = TRUE),
      CommonNoveltyTailChangePct = 100 * (mean(p_common <= .01, na.rm = TRUE) - mean(p_before <= .01, na.rm = TRUE)),
      NoiseChangedPct = if (!is.null(before$cores)) 100 * mean((original$cluster == 0L) != (shrunk$cluster == 0L), na.rm = TRUE) else NA_real_,
      OriginalNoisePct = if (!is.null(before$cores)) 100 * mean(original$cluster == 0L, na.rm = TRUE) else NA_real_,
      ExportedNoisePct = if (!is.null(before$cores)) 100 * mean(shrunk$cluster == 0L, na.rm = TRUE) else NA_real_,
      SupportChangedPct = if (!is.null(before$cores)) 100 * mean((original$cluster > 0L) != (shrunk$cluster > 0L), na.rm = TRUE) else NA_real_),
      by_node = by_node)
  }
  list(training = Summarize(model$DataWithClusters), synthetic = Summarize(.SimulateReference(model)$data),
    policy = "Original and exported frozen scorers; actual separately calibrated NoveltyP shifts plus CommonNovelty fields using the original common reference; absolute shifts and signed tail-share changes in percentage points. Aggregates only.")
}

.ClusterSensitivitySentence <- function(sensitivity) {
  Describe <- function(summary, label) paste0(label, " n=", summary$N, ": mean ARI ", sprintf("%.3f", summary$MeanARI),
    "; boundary changes ", if (is.finite(summary$BoundaryChangedPct)) sprintf("%.1f%%", summary$BoundaryChangedPct) else "not assessed",
    "; median/95th/max absolute NoveltyP shifts ",
    paste(sprintf("%.4f", unlist(summary[c("NoveltyShiftMedian", "NoveltyShiftP95", "NoveltyShiftMax")])), collapse = "/"),
    "; change at NoveltyP <= 0.01 ", sprintf("%+.2f", summary$NoveltyTailChangePct), " percentage points; common-reference 95th/max shifts ",
    sprintf("%.4f/%.4f", summary$CommonNoveltyShiftP95, summary$CommonNoveltyShiftMax),
    if (is.finite(summary$NoiseChangedPct)) paste0("; noise/support changes ", sprintf("%.1f%%", summary$NoiseChangedPct)) else "", ".")
  paste("Export sensitivity:", Describe(sensitivity$training$summary, "Training"), Describe(sensitivity$synthetic$summary, "Synthetic"))
}

#' Compare pooled export thresholds
#' @param model A full finalized model with training rows. Shareable models cannot
#'   recover the training sensitivity and must be evaluated before export.
#' @param sparse_min Positive integer thresholds to evaluate.
#' @return A table with one row per threshold, training and synthetic agreement,
#'   mean ARI, boundary-status changes, NoveltyP shifts and tail-rate changes.
#' @noRd
.Cluster_ShareSensitivity <- function(model, sparse_min = c(2, 3, 5, 10)) {
  if (inherits(model, "ShareableClusterModel") || !is.null(model$ProjectionParameters) || is.null(model$DataWithClusters))
    stop(".Cluster_ShareSensitivity() requires a full model with training rows; run it before Cluster_CreateShareableModel().", call. = FALSE)
  if (!is.numeric(sparse_min) || !length(sparse_min) || anyNA(sparse_min) || any(!is.finite(sparse_min)) || any(sparse_min < 1 | sparse_min != floor(sparse_min)))
    stop("sparse_min must contain positive integers.", call. = FALSE)
  dplyr::bind_rows(lapply(sparse_min, function(value) {
    shared <- suppressMessages(Cluster_CreateShareableModel(model, sparse_min = value))
    training <- shared$Specification$sharing$sensitivity$training$summary
    synthetic <- shared$Specification$sharing$sensitivity$synthetic$summary
    names(synthetic) <- paste0("Synthetic", names(synthetic))
    dplyr::bind_cols(tibble::tibble(SparseMin = as.integer(value)), training, synthetic)
  }))
}
