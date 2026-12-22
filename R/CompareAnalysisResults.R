#' Compare aligned estimates against a reference analysis
#'
#' @param results Named list of data frames, one estimate per identifier.
#' @param id_var,estimate_var,low_var,high_var,p_var,fdr_var,n_var Column names.
#'   Use NULL for unavailable optional columns (intervals, probabilities, N).
#' @param reference Reference name.
#' @param scales Named effect scale declarations, otherwise read EffectScale.
#'   A single string declares a common scale for all tables.
#' @param null_value No-effect value (one for odds ratios).
#' @param alpha Significance cutoff applied to supplied values without readjustment.
#' @param codebook Optional feature labels.
#' @param TopN Number of reference-ranked features in the forest.
#' @return Aligned rows, missing keys, duplicate and unmatched diagnostics,
#'   changes, correlations and plots. All ambiguous duplicates are excluded.
#'   Relative change divides the signed difference by absolute distance of the
#'   reference from the null. Correlations use paired finite estimates.
#' @examples
#' df_a <- data.frame(Variable=letters[1:3],Estimate=1:3)
#' CompareAnalysisResults(list(Base=df_a,Repeat=df_a),scales="beta")
#' @export
CompareAnalysisResults <- function(
  results, id_var = "Variable", estimate_var = "Estimate",
  low_var = "ConfLow", high_var = "ConfHigh", p_var = "PValue", fdr_var = "PValueFDR", n_var = "N",
  reference = names(results)[1], scales = NULL, null_value = 0, alpha = .05, codebook = NULL, TopN = 20
) {
  keys <- names(results)
  if (length(keys) < 2 || anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys) || !reference %in% keys) stop("Name at least two analyses and choose a reference.")
  if (length(scales) == 1) scales <- stats::setNames(rep(scales, length(keys)), keys)
  declared <- unique(unlist(lapply(results, function(df_input) as.character(df_input[["EffectScale"]]))))
  if (length(declared) > 1) stop("Incompatible effect scales in input metadata.")
  if (length(declared) && !is.null(scales) && any(scales != declared)) stop("Declared scales conflict with input metadata.")
  audits <- list()
  rows <- list()
  for (k in keys) {
    df_input <- results[[k]]
    if (!is.data.frame(df_input) || !all(c(id_var, estimate_var) %in% names(df_input))) stop("Missing identifier or estimate in ", k)
    scale <- unique(as.character(df_input[["EffectScale"]]))
    if (!is.null(scales)) {
      if (!k %in% names(scales)) stop("Missing scale.")
      if (length(scale) > 1) stop("Mixed scales in ", k)
      scale <- scales[[k]]
    }
    if (length(scale) != 1 || is.na(scale) || !nzchar(scale)) stop("Declare one effect scale per analysis.")
    ids <- as.character(df_input[[id_var]])
    invalid <- is.na(ids) | !nzchar(trimws(ids))
    duplicates <- duplicated(ids) | duplicated(ids, fromLast = TRUE)
    audits[[k]] <- data.frame(Analysis = rep(k, length(ids)), Row = seq_along(ids), ID = ids, Missing = invalid, Duplicate = duplicates)
    ReadColumn <- function(v) {
      if (is.null(v) || !v %in% names(df_input)) {
        return(rep(NA_real_, length(ids)))
      }
      if (!is.numeric(df_input[[v]])) stop("Expected numeric ", v)
      df_input[[v]]
    }
    rows[[k]] <- tibble::tibble(Analysis = k, ID = ids, Scale = scale, Estimate = ReadColumn(estimate_var), Low = ReadColumn(low_var), High = ReadColumn(high_var), P = ReadColumn(p_var), FDR = ReadColumn(fdr_var), N = ReadColumn(n_var))[!invalid & !duplicates, ]
  }
  df_all <- dplyr::bind_rows(rows)
  if (length(unique(c(df_all$Scale, scales))) > 1) stop("Incompatible effect scales.")
  df_audit <- dplyr::bind_rows(audits)
  df_grid <- expand.grid(ID = unique(df_audit$ID[!df_audit$Missing]), Analysis = keys, stringsAsFactors = FALSE)
  df_aligned <- dplyr::left_join(df_grid, dplyr::mutate(df_all, Present = TRUE), by = c("ID", "Analysis"), relationship = "one-to-one")
  df_aligned$Label <- vapply(df_aligned$ID, FeatureDisplayLabel, character(1), data = list(), codebook = codebook)
  df_aligned$Category <- dplyr::case_when(df_aligned$FDR <= alpha ~ "FDR", df_aligned$P <= alpha ~ "Nominal", is.na(df_aligned$P) & is.na(df_aligned$FDR) ~ NA_character_, TRUE ~ "NS")
  df_ref <- df_aligned[df_aligned$Analysis == reference, ]
  df_changes <- df_aligned[df_aligned$Analysis != reference, ]
  idx <- match(df_changes$ID, df_ref$ID)
  df_changes$Reference <- df_ref$Estimate[idx]
  df_changes$ReferenceCategory <- df_ref$Category[idx]
  df_changes$NChange <- df_changes$N - df_ref$N[idx]
  df_changes <- df_changes %>% dplyr::mutate(
    Change = .data$Estimate - .data$Reference, AbsoluteChange = abs(.data$Change),
    RelativeChange = .data$Change / dplyr::na_if(abs(.data$Reference - null_value), 0),
    Concordant = sign(.data$Estimate - null_value) == sign(.data$Reference - null_value),
    CategoryChanged = .data$Category != .data$ReferenceCategory
  )
  df_cor <- dplyr::bind_rows(lapply(setdiff(keys, reference), function(k) {
    paired <- df_changes$Analysis == k & is.finite(df_changes$Estimate) & is.finite(df_changes$Reference)
    Cor <- function(method) if (sum(paired) > 1) suppressWarnings(stats::cor(df_changes$Reference[paired], df_changes$Estimate[paired], method = method)) else NA_real_
    data.frame(Analysis = k, Pairs = sum(paired), Pearson = Cor("pearson"), Spearman = Cor("spearman"))
  }))
  selected <- utils::head(df_ref$ID[order(df_ref$P, -abs(df_ref$Estimate - null_value))], TopN)
  label <- unique(c(df_all$Scale, declared, scales))
  plots <- list(
    Forest = ggplot2::ggplot(df_aligned[df_aligned$ID %in% selected, ], ggplot2::aes(.data$Estimate, .data$Label)) +
      ggplot2::geom_vline(xintercept = null_value, linetype = 2) +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$Low, xmax = .data$High), orientation = "y", na.rm = TRUE) +
      ggplot2::geom_point(na.rm = TRUE) +
      ggplot2::facet_grid(~Analysis) +
      ggplot2::labs(x = label, y = NULL) +
      ggplot2::theme_bw(),
    Scatter = ggplot2::ggplot(df_changes, ggplot2::aes(.data$Reference, .data$Estimate)) +
      ggplot2::geom_abline(linetype = 2) +
      ggplot2::geom_point(na.rm = TRUE) +
      ggplot2::facet_wrap(~Analysis) +
      ggplot2::labs(x = paste(reference, label), y = label) +
      ggplot2::theme_bw(),
    Concordance = ggplot2::ggplot(df_changes, ggplot2::aes(.data$Analysis, .data$Label, fill = .data$Concordant)) +
      ggplot2::geom_tile() +
      ggplot2::theme_bw()
  )
  list(
    Aligned = df_aligned, Missing = df_audit[df_audit$Missing, ], Duplicates = df_audit[df_audit$Duplicate, ],
    Unmatched = df_aligned[is.na(df_aligned$Present), ], Changes = df_changes, Correlations = df_cor, Plots = plots,
    Metadata = list(reference = reference, null_value = null_value, scale = label, alpha = alpha)
  )
}
