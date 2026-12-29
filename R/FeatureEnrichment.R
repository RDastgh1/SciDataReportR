# Internal accessors only. Domain packages own identifier mapping.
FeatureMembers <- function(x) {
  if (is.list(x) && is.list(x[["FeatureSets"]]) && !is.null(x$FeatureSets)) x <- x$FeatureSets
  if (is.data.frame(x)) {
    stopifnot(all(c("FeatureSet", "Variable") %in% names(x)), !anyNA(x$FeatureSet))
    x <- split(as.character(x$Variable), x$FeatureSet)
  }
  if (!is.list(x) || !length(x) || is.null(names(x)) || anyDuplicated(names(x)) ||
    anyNA(names(x)) || any(!nzchar(trimws(names(x)))) ||
    !all(vapply(x, function(v) is.character(v) && !anyNA(v) && all(nzchar(trimws(v))), logical(1)))) {
    stop("Supply uniquely named character sets without missing identifiers.")
  }
  lapply(x, unique)
}

SetThresholds <- function(size_thresholds) {
  if (is.null(size_thresholds)) return(NULL)
  if (!is.numeric(size_thresholds) || !is.null(dim(size_thresholds)) || !length(size_thresholds) ||
      any(!is.finite(size_thresholds)) || any(size_thresholds < 1 | size_thresholds != floor(size_thresholds))) {
    stop("size_thresholds must contain positive integers or be NULL.")
  }
  unique(size_thresholds)
}

SetCoverage <- function(collections, sets, universe, min_size, max_size, size_thresholds) {
  if (length(min_size) != 1 || length(max_size) != 1 || !is.finite(min_size) || min_size < 1 || max_size < min_size) stop("Invalid set size limits.")
  df_ref <- collections[["Coverage"]]
  keys <- names(sets)
  df_out <- tibble::tibble(Key = keys, Source = "Collection", Term = keys, OriginalSize = unname(lengths(sets)))
  if (is.data.frame(df_ref)) {
    i <- match(keys, df_ref$FeatureSet)
    if (anyNA(i) || anyDuplicated(df_ref$FeatureSet)) stop("Coverage must uniquely identify each FeatureSet.")
    for (k in intersect(c("Source", "Term"), names(df_ref))) df_out[[k]] <- as.character(df_ref[[k]][i])
    if (anyNA(df_out)) stop("Missing source or term.")
  }
  df_out$Size <- unname(lengths(lapply(sets, intersect, y = universe)))
  df_out$Fraction <- ifelse(df_out$OriginalSize > 0,df_out$Size/df_out$OriginalSize,NA_real_)
  df_out$Eligible <- df_out$Size >= min_size & df_out$Size <= max_size
  for (threshold in size_thresholds) {
    df_out[[sprintf("Meets%.0f", threshold)]] <- df_out$Size >= threshold
  }
  df_out
}

SetLinks <- function(sets, codebook = NULL) {
  vars_ids <- as.character(unlist(sets, use.names = FALSE))
  df_out <- tibble::tibble(Key = rep(names(sets), lengths(sets)), Variable = vars_ids, Label = vars_ids)
  if (!is.null(codebook)) {
    if (anyDuplicated(codebook$Variable)) stop("Duplicate codebook variables.")
    labels <- as.character(codebook$Label[match(vars_ids, codebook$Variable)])
    ok <- !is.na(labels) & nzchar(labels)
    df_out$Label[ok] <- labels[ok]
  }
  df_out
}

SetAdjust <- function(df_results, by, method) {
  if (!nrow(df_results)) {
    df_results$Tests <- integer()
    df_results$FDR <- numeric()
    df_results$AdjustedPValue <- numeric()
    return(df_results)
  }
  if (length(by)) df_results <- dplyr::group_by(df_results, dplyr::across(dplyr::all_of(by)))
  df_results %>%
    dplyr::mutate(
      Tests = sum(is.finite(.data$PValue)),
      FDR = ComparisonAdjust(.data$PValue, "BH"),
      AdjustedPValue = ComparisonAdjust(.data$PValue, method)
    ) %>%
    dplyr::ungroup()
}

SetDisplays <- function(out, sets, effect, overlap, top_n, combined) {
  df_all <- out$Results
  df_show <- df_all[is.finite(df_all$FDR) & is.finite(df_all[[effect]]), ]
  if (!is.null(top_n) && (!is.finite(top_n) || top_n < 1)) stop("Invalid top_n.")
  if (nrow(df_show)) {
    df_show$Display <- if (combined) paste(df_show$Source, df_show$Term, sep = " / ") else df_show$Term
    key <- paste(df_show$Source,df_show$Term,sep="\r")
    collision <- names(which(vapply(split(df_show$Key,key),function(ids) length(unique(ids))>1,logical(1))))
    if (length(collision)) df_show$Display[key %in% collision] <- paste(df_show$Display[key %in% collision], df_show$Key[key %in% collision])
    source <- if (!combined) "Source"
    grouped <- "Group" %in% names(df_show)
    df_show$Comparison <- if (grouped && length(unique(df_show$Group)) > 1) paste(df_show$Group, df_show$Display, sep = " / ") else df_show$Display
    out$Plots$Enrichment <- Pathway_PlotEnrichment(df_show, "Comparison", effect,
      metric_var = "AdjustedPValue", cutoff = out$Metadata$Cutoff,
      collection_var = source,
      size_var = "Size", max_pathways = top_n, signed = TRUE
    )
    if (grouped) {
      out$Plots$Heatmap <- Pathway_PlotEnrichment(df_show, "Display", effect,
        metric_var = "AdjustedPValue", cutoff = out$Metadata$Cutoff,
        plot_type = "matrix",
        outcome_var = "Group", collection_var = source, max_pathways = top_n
      )
    } else {
      out$Plots$Bars <- Pathway_PlotEnrichment(df_show, "Display", effect,
        metric_var = "AdjustedPValue", cutoff = out$Metadata$Cutoff,
        plot_type = "barplot",
        signed = TRUE, collection_var = source, max_pathways = top_n
      )
    }
  }
  out$Plots$Coverage <- ggplot2::ggplot(out$Coverage, ggplot2::aes(.data$OriginalSize, .data$Size, color = .data$Source,
    text = FormatPlotTooltip(Source = .data$Source, Original = .data$OriginalSize, Retained = .data$Size))) +
    ggplot2::geom_point(alpha = .5) +
    ggplot2::theme_bw()
  keys <- if (identical(overlap, "significant")) unique(out$Significant$Key) else if (identical(overlap, "all")) unique(df_all$Key) else if (identical(overlap, "top")) utils::head(unique(df_all$Key), top_n) else overlap
  if (!all(keys %in% names(sets))) stop("Unknown overlap keys.")
  df_nodes <- out$Coverage[match(unique(keys), out$Coverage$Key), ]
  df_nodes$Pathway <- df_nodes$Key
  df_nodes$PathwayName <- df_nodes$Term
  df_edges <- Pathway_CalculateOverlap(SetLinks(sets[unique(keys)]), "Key", "Variable")
  out$Overlap <- list(nodes = df_nodes, edges = df_edges, Nodes = nrow(df_nodes), Edges = nrow(df_edges))
  if (nrow(df_nodes) > 1 && nrow(df_edges) > 0 && requireNamespace("igraph", quietly = TRUE) && requireNamespace("ggraph", quietly = TRUE)) {
    out$Plots$Overlap <- Pathway_PlotOverlapNetwork(out$Overlap)
  }
  if (!is.null(out$Groups)) out$ContributorSets <- stats::setNames(df_all$Drivers,paste(df_all$Group,df_all$Key,sep="__"))
  out$Metadata$Version <- as.character(utils::packageVersion("SciDataReportR"))
  class(out) <- "feature_enrichment"
  out
}

#' @export
print.feature_enrichment <- function(x, ...) {
  cat(nrow(x$Results), "tests,", nrow(x$Significant), "significant,", nrow(x$Failures), "failed\n")
  invisible(x)
}

#' Test overrepresentation of selected feature groups
#'
#' Test whether a selected list contains more members of a feature set than
#' expected given the features available for selection. Use the full list of
#' tested features as the background. For a ranked list, use [FeatureSet_AnalyzeGSEA()].
#'
#' @details
#' All eligible sets including zero hits enter adjustment. The minimum hit count
#' filters discoveries only. OddsRatio is the sample cross-product ratio unless
#' exact is requested, which gives Fisher conditional estimates and one-sided intervals.
#' @param collections Named character sets, long FeatureSet and Variable data, or
#' list with FeatureSets and optional Coverage (FeatureSet, Source, Term).
#' @param selected Feature vector, named group list, or Group and Variable data frame.
#' @param background Explicit universe in the same identifier space.
#' @param min_size,max_size Inclusive set size limits after restriction.
#' @param min_hits Minimum hits to report a discovery.
#' @param adjustment Adjustment by group and source, group, source, or all tests.
#' @param method Method for AdjustedPValue and significance filtering. FDR columns always use BH.
#' @param cutoff Discovery threshold.
#' @param outside Error on or audit and discard selected IDs outside the universe.
#' @param exact Use slower one-sided Fisher tests with confidence intervals.
#' @param overlap Significant, all, top, explicit keys or NULL to omit.
#' @param overlap_members Use tested, input or contributing members.
#' @param top_n Display limit per collection.
#' @param combined Combine collection panels.
#' @param size_thresholds Positive integer cutoffs for logical Meets columns based on distinct
#' tested members (background for ORA, ranked universe for GSEA), including coverage.
#' Duplicates retain first occurrence. NULL disables flags. Metadata$SizeThresholds
#' records the cutoffs. Flags never change the testing family.
#' @param codebook Optional Variable and Label data.
#' @return `$Results` includes eligible sets, including those with zero hits. `FDR`
#' uses BH within the selected family and `GlobalFDR` uses BH across all tests.
#' `AdjustedPValue` and `GlobalAdjustedPValue` use `method`. `$Significant`
#' requires `AdjustedPValue < cutoff` and at least `min_hits`. Check `$Coverage`,
#' `$ExcludedSets` and `$Contributors` to see which features contributed.
#'
#' @examples
#' sets <- list(Inflammation = c("IL6", "TNF", "CRP", "IL1B"),
#'              Complement = c("C3", "C4", "C5", "C9"))
#' vars_Tested <- c(unlist(sets, use.names = FALSE), "ALB", "TF", "APOA1", "IGF1")
#' vars_Selected <- c("IL6", "TNF", "CRP", "ALB")
#' fit <- FeatureSet_AnalyzeORA(sets, vars_Selected, vars_Tested, min_size = 3)
#' fit$Results
#' @export
#' @seealso [FeatureSet_AnalyzeGSEA()],
#'   [FeatureSet_FormatLeadingEdgeMembers()],
#'   [FeatureSet_AnnotateSignatures()],
#'   [PCA_CreateObject()]
FeatureSet_AnalyzeORA <- function(
  collections, selected, background, min_size = 1, max_size = Inf, min_hits = 1,
  adjustment = c("group_source", "group", "source", "pooled"), method = "BH", cutoff = .05,
  outside = c("error", "drop"), exact = FALSE, overlap = "significant",
  overlap_members = c("tested", "input", "contributors"), top_n = 15, combined = FALSE, codebook = NULL,
  size_thresholds = c(5, 10, 15)
) {
  adjustment <- match.arg(adjustment)
  outside <- match.arg(outside)
  overlap_members <- match.arg(overlap_members)
  if (length(cutoff)!=1 || !is.finite(cutoff) || cutoff<0 || cutoff>1) stop("Invalid cutoff.")
  sets <- FeatureMembers(collections)
  if (!is.character(background) || !length(background) || anyNA(background) || any(!nzchar(background))) stop("Supply a nonempty background.")
  if (length(min_hits)!=1 || !is.finite(min_hits) || min_hits<0 || min_hits!=floor(min_hits)) stop("Invalid minimum hits.")
  if (is.character(selected)) selected <- list(Selected = selected)
  if (is.data.frame(selected)) {
    if (!all(c("Group", "Variable") %in% names(selected)) || anyNA(selected$Group)) stop("Supply Group and Variable.")
    selected <- split(as.character(selected$Variable), selected$Group)
  }
  duplicate_counts <- vapply(selected,function(x) sum(duplicated(x)),integer(1))
  groups <- FeatureMembers(selected)
  excluded <- lapply(groups, setdiff, y = background)
  if (outside == "error" && any(lengths(excluded))) stop("Selected features outside background.")
  groups <- lapply(groups, intersect, y = background)
  universe <- unique(background)
  n <- length(universe)
  size_thresholds <- SetThresholds(size_thresholds)
  df_cov <- SetCoverage(collections, sets, universe, min_size, max_size, size_thresholds)
  tested <- lapply(sets, intersect, y = universe)
  eligible <- tested[df_cov$Eligible]
  df_ref <- df_cov[df_cov$Eligible, ]
  df_tests <- dplyr::bind_rows(lapply(names(groups), function(k) {
    members <- groups[[k]]
    m <- length(members)
    drivers <- lapply(eligible, intersect, y = members)
    a <- unname(lengths(drivers))
    b <- m - a
    cc <- df_ref$Size - a
    dd <- n - m - cc
    df <- df_ref
    df$Group <- rep(k, nrow(df))
    df$Members <- rep(m, nrow(df))
    df$Background <- rep(n, nrow(df))
    df$Hits <- a
    df$Expected <- df$Size * m / n
    df$FoldEnrichment <- if (m) a / df$Expected else rep(NA_real_, nrow(df))
    df$Drivers <- unname(drivers)
    df$PValue <- if (m) stats::phyper(a - 1, df$Size, n - df$Size, m, lower.tail = FALSE) else rep(NA_real_, nrow(df))
    df$OddsRatio <- a * as.numeric(dd) / (b * as.numeric(cc))
    df$ConfLow <- df$ConfHigh <- rep(NA_real_, nrow(df))
    if (exact && m) {
      for (i in seq_len(nrow(df))) {
        fit <- stats::fisher.test(matrix(c(a[i], b[i], cc[i], dd[i]), 2), alternative = "greater")
        df[i, c("PValue", "OddsRatio", "ConfLow", "ConfHigh")] <- as.list(unname(c(fit$p.value, fit$estimate, fit$conf.int)))
      }
    }
    df
  }))
  by <- switch(adjustment,
    group_source = c("Group", "Source"),
    group = "Group",
    source = "Source",
    pooled = character()
  )
  df_tests <- SetAdjust(df_tests, by, method) %>% dplyr::arrange(.data$AdjustedPValue, .data$PValue)
  df_tests$GlobalFDR <- ComparisonAdjust(df_tests$PValue, "BH")
  df_tests$GlobalAdjustedPValue <- ComparisonAdjust(df_tests$PValue, method)
  df_sig <- dplyr::filter(df_tests, .data$AdjustedPValue < cutoff, .data$Hits >= min_hits)
  if (anyDuplicated(paste(df_tests$Group,df_tests$Key,sep="__"))) stop("Group and set contributor keys collide.")
  df_links <- SetLinks(stats::setNames(df_tests$Drivers, df_tests$Key), codebook)
  df_links$Group <- rep(df_tests$Group, df_tests$Hits)
  out <- list(
    Results = df_tests, Significant = df_sig, Groups = groups, Background = universe,
    Membership = SetLinks(tested, codebook), Contributors = df_links, Coverage = df_cov,
    SuggestedLabels = df_sig[!duplicated(df_sig$Group), c("Group", "Source", "Term", "FDR", "AdjustedPValue", grep("^Meets", names(df_sig), value = TRUE))],
    Failures = df_tests[!is.finite(df_tests$PValue), ], ExcludedSets = df_cov[!df_cov$Eligible, ],
    Diagnostics = list(DuplicateSelected = duplicate_counts, Outside = excluded, EmptyGroups = names(groups)[!lengths(groups)], DuplicateBackground = sum(duplicated(background))),
    Metadata = list(Adjustment = adjustment, Method = method, Cutoff = cutoff, SizeThresholds = size_thresholds, Exact = exact, OverlapMembers = overlap_members, Call = match.call())
  )
  members <- switch(overlap_members,
    input = sets,
    tested = tested,
    contributors = lapply(tested, intersect, y = unique(unlist(groups)))
  )
  SetDisplays(out, members, "FoldEnrichment", overlap, top_n, combined)
}
#' Gene set enrichment analysis (GSEA) of ranked features
#'
#' Perform gene set enrichment analysis (GSEA) using a ranked list of genes,
#' proteins, metabolites or other measurements and a collection of feature sets.
#'
#' @details
#' Use one statistic per feature from the same comparison. Keep the full
#' ranking, including features that were not statistically significant.
#' The background includes all features with finite scores unless you restrict
#' it with `universe`. Names in the ranking must match those in the sets.
#' Check `Coverage` for the number of matched features in each set.
#'
#' With signed regression coefficients, a positive normalized enrichment
#' score (NES) indicates that members of the set tend to occur toward the
#' positive end of the ranking. A negative NES indicates enrichment toward
#' the negative end. Reversing the comparison reverses the ranking.
#'
#' Use GSEA to ask whether members of a set tend to rank together at one
#' end of the list. Use [FeatureSet_AnalyzeORA()] to ask whether a set is
#' overrepresented in a list you have already selected.
#' @inheritParams FeatureSet_AnalyzeORA
#' @param ranks Named numeric statistics, data frame or list with Results.
#' @param feature_var,score_var Columns in tabular rankings.
#' @param unit Analysis unit recorded for provenance.
#' @param universe Optional explicit measured, tested or mapped IDs. Defaults to all finite scores.
#' @param duplicate_method Handling repeated ranking keys.
#' @param algorithm fgsea backend.
#' @param nperm Deprecated. Use `n_perm`.
#' @param n_perm Simple permutation count.
#' @param score_type Automatic uses positive for nonnegative scores, standard otherwise.
#' @param gsea_param,eps Rank weight and multilevel precision.
#' @param seed Local seed, or NULL for caller-controlled random state.
#' @param BPPARAM Optional BiocParallel backend. Defaults to serial.
#' @param by_source Run fgsea separately per source before adjustment.
#' @param sensitivity_size Re-adjust retained tests at this minimum size without refitting.
#' NULL skips adjustment, returns a zero-row Sensitivity table with the Results schema
#' and omits SensitivityFDR. Use 15 for the previous default.
#' @param collapse Optionally collapse significant sets within each source.
#' @param curves Keys to display with fgsea enrichment curves.
#' @param overlap_members Tested, original input or leading-edge memberships.
#' @param adjustment Adjust within source or across all tests.
#' @return `Results` contains one row per tested set. `FDR` uses the
#' Benjamini-Hochberg adjustment. `AdjustedPValue` uses `method` and determines
#' which sets appear in `Significant`. `LeadingEdge` lists the features that
#' contribute to the enrichment score. `Coverage` includes sets that did not
#' meet the size criteria.
#'
#' @references
#' Ranked enrichment uses `fgsea`.
#'
#' Korotkevich G, Sukhov V, Sergushichev A (2019). Fast gene set enrichment
#' analysis. bioRxiv. \doi{10.1101/060012}
#'
#' @examples
#' if (requireNamespace("fgsea", quietly = TRUE)) {
#'   # Simulate a protein panel with higher inflammatory markers in cases
#'   sets <- list(Inflammation = c("IL6", "TNF", "CRP", "IL1B"),
#'                Complement = c("C3", "C4", "C5", "C9"))
#'   vars_Proteins <- c(unlist(sets, use.names = FALSE), "ALB", "TF", "APOA1", "IGF1")
#'   set.seed(12)
#'   df_Panel <- data.frame(Case = rep(0:1, each = 30))
#'   for (v in vars_Proteins) {
#'     df_Panel[[v]] <- rnorm(60) + df_Panel$Case * (v %in% sets$Inflammation)
#'   }
#'
#'   # Rank all proteins by the estimated difference between cases and controls
#'   df_Results <- data.frame(Variable = vars_Proteins)
#'   df_Results$Estimate <- vapply(vars_Proteins, function(v) {
#'     coef(lm(df_Panel[[v]] ~ Case, data = df_Panel))[2]
#'   }, numeric(1))
#'
#'   # The example sets are small. The default minimum is 10 matched features.
#'   fit <- FeatureSet_AnalyzeGSEA(sets, df_Results, min_size = 3,
#'     algorithm = "simple", n_perm = 1000)
#'   fit$Results[c("Term", "Size", "NES", "FDR")]
#'   fit$LeadingEdge
#' }
#' @export
#' @seealso [See full example](https://rdastgh1.github.io/SciDataReportR/articles/FeatureSetInterpretation.html)
#' @seealso [FeatureSet_AnalyzeORA()],
#'   [FeatureSet_FormatLeadingEdgeMembers()]
FeatureSet_AnalyzeGSEA <- function(
  collections, ranks, feature_var = "Variable", score_var = "Estimate",
  unit = c("assay", "identifier"), universe = NULL, duplicate_method = c("error", "max_abs", "mean", "median", "first"),
  min_size = 10, max_size = 500, algorithm = c("auto", "simple", "multilevel"), n_perm = 10000,
  score_type = c("auto", "std", "pos", "neg"), gsea_param = 1, eps = 1e-10, seed = 23492, BPPARAM = NULL,
  by_source = FALSE, adjustment = c("source", "pooled"), method = "BH", cutoff = .05,
  sensitivity_size = NULL, collapse = FALSE, overlap = "significant", overlap_members = c("tested", "input", "leading"),
  top_n = 15, combined = FALSE, curves = NULL, codebook = NULL,
  size_thresholds = c(5, 10, 15)
,
    nperm = lifecycle::deprecated()) {
  if (lifecycle::is_present(nperm)) {
    if (!missing(n_perm)) stop("Supply only one of nperm and n_perm.")
    lifecycle::deprecate_warn("23.0.0", "FeatureSet_AnalyzeGSEA(nperm)", "FeatureSet_AnalyzeGSEA(n_perm)")
    n_perm <- nperm
  }
  nperm <- n_perm
  if (!requireNamespace("fgsea", quietly = TRUE) || !requireNamespace("BiocParallel", quietly = TRUE)) stop("Install fgsea and BiocParallel.")
  if (!is.null(seed)) withr::local_seed(seed)
  if (is.null(BPPARAM)) BPPARAM <- BiocParallel::SerialParam()
  if (length(cutoff)!=1 || !is.finite(cutoff) || cutoff<0 || cutoff>1) stop("Invalid cutoff.")
  sets <- FeatureMembers(collections)
  unit <- match.arg(unit)
  algorithm <- match.arg(algorithm)
  score_type <- match.arg(score_type)
  duplicate_method <- match.arg(duplicate_method)
  adjustment <- match.arg(adjustment)
  overlap_members <- match.arg(overlap_members)
  if (is.list(ranks) && !is.data.frame(ranks)) ranks <- ranks$Results
  if (is.data.frame(ranks)) {
    if (!feature_var %in% names(ranks) && feature_var == "Variable") feature_var <- "Predictor"
    if (!all(c(feature_var, score_var) %in% names(ranks))) stop("Missing ranking columns.")
    ranks <- stats::setNames(ranks[[score_var]], as.character(ranks[[feature_var]]))
  }
  if (!is.numeric(ranks) || is.null(names(ranks)) || anyNA(names(ranks)) || any(!nzchar(names(ranks)))) stop("Supply named numeric ranks.")
  if (is.null(universe)) universe <- unique(names(ranks))
  if (!is.character(universe) || anyNA(universe)) stop("Invalid universe.")
  removed <- !is.finite(ranks) | !names(ranks) %in% universe
  dropped <- ranks[removed]
  ranks <- ranks[!removed]
  duplicates <- unique(names(ranks)[duplicated(names(ranks))])
  if (length(duplicates)) {
    if (duplicate_method == "error") stop("Duplicate ranks.")
    ranks <- vapply(split(ranks, factor(names(ranks), levels = unique(names(ranks)))), function(v) {
      switch(duplicate_method,
        first = v[1],
        max_abs = v[which.max(abs(v))],
        mean = mean(v),
        median = stats::median(v)
      )
    }, numeric(1))
  }
  if (!is.null(sensitivity_size) && (!is.numeric(sensitivity_size) || length(sensitivity_size) != 1 ||
      !is.finite(sensitivity_size) || sensitivity_size < 1)) stop("Invalid sensitivity size.")
  if (length(unique(ranks)) < 2 || !is.finite(gsea_param) || gsea_param < 0 || eps < 0 || eps > 1 ||
    !is.finite(nperm) || nperm < 1 || nperm != floor(nperm)) {
    stop("Check ranking variation and fgsea settings.")
  }
  ranks <- sort(ranks, decreasing = TRUE)
  if (score_type == "auto") score_type <- if (all(ranks >= 0)) "pos" else "std"
  size_thresholds <- SetThresholds(size_thresholds)
  df_cov <- SetCoverage(collections, sets, names(ranks), min_size, max_size, size_thresholds)
  df_cov$Eligible <- df_cov$Eligible & df_cov$Size < length(ranks)
  tested <- lapply(sets, intersect, y = names(ranks))
  keys <- df_cov$Key[df_cov$Eligible]
  batches <- if (by_source) split(keys, df_cov$Source[df_cov$Eligible]) else list(keys)
  Run <- function(k) {
    args <- list(
      pathways = sets[k], stats = ranks, minSize = min_size, maxSize = max_size,
      scoreType = score_type, gseaParam = gsea_param, BPPARAM = BPPARAM
    )
    if (algorithm == "simple") args$nperm <- nperm else args$eps <- eps
    do.call(switch(algorithm,
      auto = fgsea::fgsea,
      simple = fgsea::fgseaSimple,
      multilevel = fgsea::fgseaMultilevel
    ), args)
  }
  raw <- if (length(keys)) lapply(batches, Run) else list()
  df_raw <- dplyr::bind_rows(tibble::tibble(pathway = character(), NES = numeric(), ES = numeric(), pval = numeric(), leadingEdge = list()), unname(raw))
  df_tests <- df_cov[match(df_raw$pathway, df_cov$Key), ]
  df_tests$NES <- df_raw$NES
  df_tests$ES <- df_raw$ES
  df_tests$PValue <- df_raw$pval
  df_tests$LeadingEdge <- df_raw$leadingEdge
  df_tests$LeadingN <- lengths(df_tests$LeadingEdge)
  df_tests$LeadingFraction <- df_tests$LeadingN / df_tests$Size
  by <- if (adjustment == "source") "Source"
  df_tests <- SetAdjust(df_tests, by, method) %>% dplyr::arrange(.data$AdjustedPValue, .data$PValue)
  df_sensitivity <- df_tests[0, ]
  if (!is.null(sensitivity_size)) {
    df_sensitivity <- SetAdjust(df_tests[df_tests$Size >= sensitivity_size, ], by, method)
    df_tests$SensitivityAdjustedPValue <- df_sensitivity$AdjustedPValue[match(df_tests$Key, df_sensitivity$Key)]
    df_tests$SensitivityFDR <- df_sensitivity$FDR[match(df_tests$Key, df_sensitivity$Key)]
  }
  df_sig <- dplyr::filter(df_tests, .data$AdjustedPValue < cutoff)
  edge <- stats::setNames(df_tests$LeadingEdge, df_tests$Key)
  df_edge <- SetLinks(edge, codebook)
  if (unit=="identifier") df_edge$Identifier <- df_edge$Variable
  df_edge$Statistic <- unname(ranks[df_edge$Variable])
  df_edge$Direction <- sign(df_tests$NES[match(df_edge$Key, df_tests$Key)])
  df_edge$Source <- df_tests$Source[match(df_edge$Key, df_tests$Key)]
  collapsed <- if (collapse) {
    lapply(split(df_sig$Key, df_sig$Source), function(k) {
      tab <- dplyr::bind_rows(raw)
      tab <- tab[match(k, tab$pathway), ]
      if (length(k) < 2) {
        return(list(mainPathways = k))
      }
      fgsea::collapsePathways(tab, sets[k], ranks, gseaParam = gsea_param)
    })
  }
  if (!all(curves %in% keys)) stop("Curves require tested keys.")
  plots <- list(Curves = stats::setNames(lapply(curves, function(k) fgsea::plotEnrichment(sets[[k]], ranks, gseaParam = gsea_param)), curves))
  if (nrow(df_tests)) {
    plots$LeadingEdge <- Pathway_PlotEnrichment(df_tests, "Term", "LeadingFraction",
      metric_var = "AdjustedPValue", cutoff = cutoff,
      collection_var = if (!combined) "Source", max_pathways = top_n
    )
  }
  out <- list(
    Results = df_tests, Raw = raw, Significant = df_sig, LeadingEdge = df_edge, LeadingEdgeSets = edge,
    Membership = SetLinks(tested, codebook), Ranking = ranks, Coverage = df_cov, Sensitivity = df_sensitivity, Collapsed = collapsed,
    ExcludedSets = df_cov[!df_cov$Eligible, ], Failures = df_tests[!is.finite(df_tests$PValue), ], Plots = plots,
    Diagnostics = list(Dropped = dropped, Duplicates = duplicates, Ties = sum(duplicated(ranks)), Missing = setdiff(universe, names(ranks))),
    Metadata = list(
      Unit = unit, Algorithm = algorithm, Seed = seed, Backend = class(BPPARAM), Weight = gsea_param,
      ScoreType = score_type, Precision = eps, Permutations = nperm, Adjustment = adjustment, Method = method,
      Cutoff = cutoff, SizeThresholds = size_thresholds, BySource = by_source, DuplicateMethod = duplicate_method, SensitivitySize = sensitivity_size,
      OverlapMembers = overlap_members, fgsea = as.character(utils::packageVersion("fgsea")), Call = match.call()
    )
  )
  SetDisplays(out, switch(overlap_members,
    tested = tested,
    input = sets,
    leading = edge
  ), "NES", overlap, top_n, combined)
}
