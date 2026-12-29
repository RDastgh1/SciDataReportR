#' Interpret parent or child WGCNA modules using feature sets
#'
#' Grey assignments remain in the panel but are never selected as groups.
#' Hubs are ranked by connectivity when available and absolute membership otherwise.
#' @param wgcna_obj A fitted WGCNA_CreateObject result.
#' @param collections Named sets accepted by FeatureSet_AnalyzeORA.
#' @param level Parent modules or submodules.
#' @param background Assay universe including grey by default.
#' @param mapped_only Restrict background to the union of input sets before size filtering.
#' @param hub_n Number of candidate hubs per group.
#' @param effects Optional feature effects named by assay.
#' @param codebook Optional feature labels.
#' @param ... Additional FeatureSet_AnalyzeORA settings.
#' @return Feature enrichment with Membership for assignments, SetMembership for
#' tested sets, Hubs and Plots. Missing splits return Status and no tests.
#' @export
#' @seealso [WGCNA_PlotModuleTraitHeatmap()],
#'   [WGCNA_CreateObject()],
#'   [FeatureSet_AnalyzeORA()]
#' @examples
#' \donttest{
#' set.seed(12)
#' df_Panel <- as.data.frame(matrix(rnorm(1200), nrow = 60))
#' vars_Panel <- names(df_Panel)
#' df_Panel[1:6] <- df_Panel[1:6] + rnorm(60, sd = 3)
#' fit <- WGCNA_CreateObject(df_Panel, vars_Panel, soft_power = 6,
#'   min_module_size = 4)
#' sets <- list(PanelA = vars_Panel[1:6], PanelB = vars_Panel[7:12])
#' enrichment <- WGCNA_ComputeModuleFeatureSetEnrichment(fit, sets)
#' enrichment$Results
#' }
WGCNA_ComputeModuleFeatureSetEnrichment <- function(
  wgcna_obj, collections, level = c("module", "submodule"),
  background = wgcna_obj$modules$Variable, mapped_only = FALSE, hub_n = 5, effects = NULL, codebook = NULL, ...
) {
  level <- match.arg(level)
  child <- level == "submodule"
  df_m <- if (child) wgcna_obj$Submodules$Assignments else wgcna_obj$modules
  if (is.null(wgcna_obj$modules$Variable)) stop("Missing WGCNA assignments.")
  if (!is.null(df_m)) df_m <- df_m[!is.na(df_m$Module) & df_m$Module != "grey", , drop = FALSE]
  if (!nrow(as.data.frame(df_m))) {
    return(list(
      Status = "No assigned groups", Diagnostics = wgcna_obj$Submodules$Status,
      Results = tibble::tibble(), Groups = list(), Plots = list()
    ))
  }
  if (anyDuplicated(df_m$Variable) || anyNA(df_m$Variable) || hub_n < 1) stop("Check assignments and hub_n.")
  df_m$Group <- as.character(if (child) df_m$Submodule else df_m$Module)
  df_m$Label <- SetLinks(list(x = df_m$Variable), codebook)$Label
  if (mapped_only) background <- intersect(background, unlist(FeatureMembers(collections), use.names = FALSE))
  df_m$InBackground <- df_m$Variable %in% background
  df_m$Centrality <- if ("Connectivity" %in% names(df_m)) df_m$Connectivity else abs(df_m$ModuleMembership)
  df_m <- df_m %>%
    dplyr::group_by(.data$Group) %>%
    dplyr::mutate(Hub = dplyr::row_number(dplyr::desc(.data$Centrality)) <= hub_n) %>%
    dplyr::ungroup()
  groups <- split(df_m$Variable, df_m$Group)
  out <- FeatureSet_AnalyzeORA(collections, groups, background, outside = "drop", codebook = codebook, ...)
  out$SetMembership <- out$Membership
  out$Hubs <- dplyr::filter(df_m, .data$Hub)
  out$Plots$Hubs <- ggplot2::ggplot(out$Hubs, ggplot2::aes(.data$Centrality, .data$Label, color = .data$Group)) +
    ggplot2::geom_point() +
    ggplot2::theme_bw()
  if (!is.null(effects)) {
    if (!is.numeric(effects) || is.null(names(effects)) || anyDuplicated(names(effects))) stop("Name effects by assay.")
    df_m$Effect <- unname(effects[df_m$Variable])
    out$Plots$Membership <- ggplot2::ggplot(df_m, ggplot2::aes(abs(.data$ModuleMembership), .data$Effect, color = .data$Group, shape = .data$Hub)) +
      ggplot2::geom_point() +
      ggplot2::theme_bw()
  }
  if (child) {
    out$Plots$Parent <- ggplot2::ggplot(df_m, ggplot2::aes(.data$Parent, fill = .data$Group)) +
      ggplot2::geom_bar() +
      ggplot2::theme_bw()
  }
  out$Membership <- df_m
  out$Status <- "ok"
  out$Metadata$Level <- level
  out
}

#' Interpret component and latent factor loadings
#'
#' Signs depend on fitted orientation. Contribution is the share of squared
#' loading magnitude within a column, not explained variance. Ranked tests
#' use all finite loadings and adjust separately per component.
#' @param object PCA or PEER fit with LoadingTable and Scores, a named matrix,
#' or data frame with Variable and numeric columns.
#' @param collections Optional named sets for exploratory enrichment.
#' @param top_n Maximum loadings per component or per sign. Inf retains all.
#' @param selection Select largest absolute weights overall or by sign.
#' @param direction Test separate signs, combined, or both.
#' @param min_loading,min_contribution Inclusive absolute loading and contribution limits.
#' @param details Optional unique feature metadata keyed by Variable, including
#' Effect for association plots, Module and Hub if available.
#' @param codebook Optional Variable and Label data.
#' @param ranked Also run GSEA for all loading vectors.
#' @param gsea_args Named settings for FeatureSet_AnalyzeGSEA.
#' @param ... Additional FeatureSet_AnalyzeORA settings.
#' @return AllLoadings, selected Loadings, Groups, Enrichment, Ranked,
#' SuggestedLabels, ExplainedVariance when supplied and Plots.
#'
#' @references
#' When `ranked = TRUE`, the ranked enrichment analysis uses `fgsea`.
#'
#' Korotkevich G, Sukhov V, Sergushichev A (2019). Fast gene set enrichment
#' analysis. bioRxiv. \doi{10.1101/060012}
#'
#' @export
#' @seealso [CreateFeatureEvidenceObj()],
#'   [PlotFeatureEvidence()],
#'   [PCA_CreateObject()],
#'   [FeatureSet_AnalyzeORA()]
#' @examples
#' # Compare the contributions of ten lipoproteins across the retained components.
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' vars_Lipids <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
#' PCA <- PCA_CreateObject(df_All, variables = vars_Lipids, rotate = "varimax")
#' annotation <- FeatureSet_AnnotateSignatures(PCA, codebook = SampleVariableTypes)
#' annotation$Loadings
FeatureSet_AnnotateSignatures <- function(
  object, collections = NULL, top_n = 10, selection = c("absolute", "per_sign"),
  direction = c("separate", "combined", "both"), min_loading = 0, min_contribution = 0, details = NULL,
  codebook = NULL, ranked = FALSE, gsea_args = list(), ...
) {
  selection <- match.arg(selection)
  direction <- match.arg(direction)
  fit <- NULL
  if (is.matrix(object)) {
    keys <- rownames(object)
    mat <- object
  } else {
    if (is.data.frame(object)) {
      df_load <- object
      columns <- names(df_load)[vapply(df_load, is.numeric, logical(1))]
    } else {
      df_load <- object$LoadingTable
      fit <- object$pcaresults
      columns <- intersect(colnames(object$Scores), names(df_load))
    }
    keys <- df_load$Variable
    mat <- as.matrix(df_load[, setdiff(columns, "Variable"), drop = FALSE])
    if (is.null(codebook)) {
      label <- intersect(c("Label", "Labels"), names(df_load))
      if (length(label)) codebook <- data.frame(Variable = keys, Label = df_load[[label[1]]])
    }
  }
  if (!is.numeric(mat) || !is.character(keys) || anyNA(keys) || anyDuplicated(keys) || any(!nzchar(keys)) ||
    is.null(colnames(mat)) || !ncol(mat) || anyDuplicated(colnames(mat)) || top_n < 1 || min_loading < 0 ||
    min_contribution < 0 || min_contribution > 1) {
    stop("Check named loading matrix and thresholds.")
  }
  labels <- SetLinks(list(x = keys), codebook)$Label
  df_all <- dplyr::bind_rows(lapply(colnames(mat), function(k) {
    v <- unname(mat[, k])
    valid <- is.finite(v)
    v[!valid] <- NA_real_
    tibble::tibble(
      Component = k, Variable = keys, Label = labels, Loading = v, Absolute = abs(v),
      Rank = rank(-abs(v), ties.method = "first", na.last = "keep"), Direction = sign(v),
      Contribution = v^2 / sum(v^2, na.rm = TRUE)
    )
  })) %>% dplyr::arrange(.data$Component, .data$Rank)
  if (!is.null(details)) {
    if (anyDuplicated(details$Variable) || !"Variable" %in% names(details)) stop("Supply unique Variable details.")
    df_all <- dplyr::left_join(df_all, details, by = "Variable", suffix = c("", ".detail"), relationship = "many-to-one")
  }
  df_sel <- dplyr::filter(df_all, .data$Absolute >= min_loading, .data$Contribution >= min_contribution, .data$Absolute > 0)
  by <- c("Component", if (selection == "per_sign") "Direction")
  df_sel <- df_sel %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(by))) %>%
    dplyr::filter(dplyr::row_number() <= top_n) %>%
    dplyr::ungroup()
  groups <- list()
  if (direction != "combined") groups <- split(df_sel$Variable, paste(df_sel$Component, ifelse(df_sel$Direction > 0, "positive", "negative")))
  if (direction != "separate") groups <- c(groups, split(df_sel$Variable, df_sel$Component))
  ora <- if (length(groups) && !is.null(collections)) FeatureSet_AnalyzeORA(collections, groups, keys, codebook = codebook, ...)
  gsea <- if (ranked) {
    lapply(stats::setNames(colnames(mat), colnames(mat)), function(k) {
      do.call(FeatureSet_AnalyzeGSEA, c(list(collections = collections, ranks = stats::setNames(mat[, k], keys), codebook = codebook), gsea_args))
    })
  }
  plots <- list(Enrichment = ora$Plots)
  plots$Loadings <- ggplot2::ggplot(df_sel, ggplot2::aes(.data$Loading, .data$Label, fill = .data$Loading,
      text = FormatPlotTooltip(Feature = .data$Label, Component = .data$Component,
        Loading = .data$Loading))) +
    ggplot2::geom_col() +
    ggplot2::facet_wrap(~Component, scales = "free_y") +
    ggplot2::theme_bw()
  plots$Heatmap <- ggplot2::ggplot(
    df_all[df_all$Variable %in% df_sel$Variable, ],
    ggplot2::aes(.data$Component, .data$Label, fill = .data$Loading,
      text = FormatPlotTooltip(Feature = .data$Label, Component = .data$Component,
        Loading = .data$Loading))
  ) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2() +
    ggplot2::theme_bw()
  if ("Effect" %in% names(df_all)) {
    plots$Associations <- ggplot2::ggplot(
      df_all,
      ggplot2::aes(.data$Loading, .data$Effect, color = .data$Component,
        text = FormatPlotTooltip(Component = .data$Component, Loading = .data$Loading, Effect = .data$Effect))
    ) +
      ggplot2::geom_point() +
      ggplot2::theme_bw()
  }
  if (nrow(df_sel)) plots$Evidence <- PlotFeatureEvidence(df_sel, "Variable", "Component", "Direction", codebook)$Plot
  list(
    AllLoadings = df_all, Loadings = df_sel, Groups = groups, Enrichment = ora, Ranked = gsea,
    SuggestedLabels = ora$SuggestedLabels, ExplainedVariance = fit$Vaccounted,
    Overlap = Pathway_CalculateOverlap(df_sel, "Component", "Variable"), Plots = plots, Metadata = list(Call = match.call())
  )
}
EvidenceResults <- function(x) {
  if (!is.data.frame(x)) x <- x$Results
  if (!is.data.frame(x)) stop("Expected a regression results table.")
  if (!"Variable" %in% names(x)) x$Variable <- x$Predictor
  if (!"FDR" %in% names(x)) x$FDR <- x$PValueFDR
  if (!is.character(x$Variable) || anyNA(x$Variable) || anyDuplicated(x$Variable)) stop("Select one result per feature before integration.")
  x
}

#' Compare results for the same features across analyses
#'
#' Combine regression results with pathway, module and signature membership
#' in one table. Use this to see which features appear in several analyses
#' and whether the direction of association changes in a sensitivity analysis.
#'
#' @param primary A regression result or its `Results` table. Select one outcome
#'   and contrast, with one row per feature. Supply `Variable` or `Predictor`,
#'   `Estimate` for comparisons, and `FDR` or `PValueFDR` to flag associations.
#' @param sensitivity Named list of results in the same format as `primary`.
#' @param gsea,ora Results from [FeatureSet_AnalyzeGSEA()] or [FeatureSet_AnalyzeORA()].
#' @param signatures Named list of FeatureSet_AnnotateSignatures results.
#' @param modules Optional module enrichment result or assignment table.
#' @param scores Optional long Variable, Term, Estimate and optional FDR table
#' for pathway score associations, one row per supporting membership.
#' @param importance Optional uniquely named numeric feature importance.
#' @param membership A data frame with one row per feature and term.
#'   Include `Variable` (the feature ID), `Term` (for example, a pathway name)
#'   and `Type` (for example, "Pathway"). Use `Source` to identify the collection.
#'   A feature belonging to two pathways should have two rows here and one
#'   row in each regression table.
#' @param variables Optional measured universe. Extra IDs are audited.
#' @param codebook Optional variable labels.
#' @param tiers Optional function returning one tier per evidence row.
#' @param cutoff Significance threshold for primary adjusted probabilities.
#' @param plot_n Maximum features to display, ordered by number of linked terms.
#' @section Reading the results:
#' `Terms` counts distinct combinations of evidence type, term and source.
#' `Collections` counts distinct nonmissing sources. `LeadingEdges` and
#' `EnrichedSets` count significant GSEA and ORA sets, respectively, in
#' which the feature contributed. These counts are NA if the corresponding
#' analysis was not supplied.
#'
#' In the example, IL6 belongs to two pathways in the same panel. Its
#' coefficient decreases from 0.32 to 0.26 after adjustment and stays positive.
#' The two pathway memberships describe the same protein. They do not
#' establish that the association was replicated in two independent samples.
#'
#' @return A list with one row per feature in `EvidenceTable`. Use `Membership`
#'   for individual links and `Summary` for counts. In `Agreement`, TRUE means
#'   the estimates are on the same side of the reference value or both equal
#'   it. Check `Comparable` before interpreting agreement. `Diagnostics` lists
#'   unmatched features, missing primary results, duplicate links and conflicts.
#'   The list also includes `Network`, `Plots` and `Metadata`.
#' @export
#' @seealso [PlotFeatureEvidence()], [FeatureSet_AnnotateSignatures()],
#'   [MakeUnivariateRegressionTable()]
#' @examples
#' # Example regression results for one outcome
#' df_Primary <- data.frame(Variable = c("IL6", "CRP", "TNF"),
#'   Estimate = c(0.32, 0.18, -0.04), FDR = c(0.01, 0.04, 0.65))
#' df_Adjusted <- data.frame(Variable = c("IL6", "CRP", "TNF"),
#'   Estimate = c(0.26, 0.12, 0.02), FDR = c(0.03, 0.09, 0.87))
#' df_Links <- data.frame(Variable = c("IL6", "CRP", "IL6", "TNF"),
#'   Term = c("Inflammatory response", "Inflammatory response",
#'            "Cytokine signaling", "Cytokine signaling"),
#'   Type = "Pathway", Source = "Example panel")
#'
#' evidence <- CreateFeatureEvidenceObj(primary = df_Primary,
#'   sensitivity = list(Adjusted = df_Adjusted), membership = df_Links)
#' evidence$EvidenceTable
#' evidence$Membership
#' # TNF changes direction after adjustment. Both estimates are close to zero.
#' evidence$Agreement
#' evidence$Diagnostics
CreateFeatureEvidenceObj <- function(
  primary = NULL, sensitivity = list(), gsea = NULL, ora = NULL, signatures = list(),
  modules = NULL, scores = NULL, importance = NULL, membership = NULL, variables = NULL, codebook = NULL, tiers = NULL, cutoff = .05, plot_n = 20
) {
  for (x in list(sensitivity, signatures)) if (length(x) && (is.null(names(x)) || anyDuplicated(names(x)) || any(!nzchar(names(x))))) stop("Name each evidence input uniquely.")
  df_primary <- if (!is.null(primary)) EvidenceResults(primary) else tibble::tibble(Variable = character())
  if (length(sensitivity) && is.null(primary)) stop("Sensitivity comparisons require primary results.")
  if (!is.null(importance) && (!is.numeric(importance) || is.null(names(importance)) || anyDuplicated(names(importance)))) stop("Name importance by feature.")
  links <- list(tibble::tibble(Variable = character(), Term = character(), Type = character(), Source = character()))
  if (!is.null(membership)) {
    if (!all(c("Variable", "Term", "Type") %in% names(membership))) stop("Invalid membership columns.")
    links$Custom <- membership
  }
  if (!is.null(gsea)) {
    links$GSEA <- gsea$LeadingEdge %>%
      dplyr::filter(.data$Key %in% gsea$Significant$Key) %>%
      dplyr::mutate(Term = gsea$Significant$Term[match(.data$Key, gsea$Significant$Key)], Type = "Leading edge")
  }
  if (!is.null(ora)) {
    links$ORA <- ora$Contributors %>%
      dplyr::inner_join(ora$Significant[, c("Key", "Group", "Source", "Term")], by = c("Key", "Group"), relationship = "many-to-one") %>%
      dplyr::mutate(Type = "ORA")
  }
  for (k in names(signatures)) {
    links[[paste0("Signature.", k)]] <- signatures[[k]]$Loadings %>%
      dplyr::transmute(Variable = .data$Variable, Term = .data$Component, Type = paste(k, "loading"), Loading = .data$Loading)
  }
  if (!is.null(modules)) {
    df_m <- if (is.data.frame(modules)) modules else modules$Membership
    if (nrow(as.data.frame(df_m))) links$Modules <- df_m %>% dplyr::mutate(Term = as.character(if ("Group" %in% names(df_m)) .data$Group else .data$Module), Type = "Module")
  }
  if (!is.null(scores)) links$Scores <- dplyr::mutate(scores, Type = "Score")
  df_links <- dplyr::bind_rows(links)
  keys <- c("Variable", "Term", "Type")
  if (anyNA(df_links[keys]) || any(!nzchar(trimws(as.matrix(df_links[keys]))))) stop("Missing evidence identifiers.")
  duplicates <- duplicated(df_links)
  df_links <- unique(df_links)
  df_conflicts <- df_links[duplicated(df_links[intersect(c(keys, "Source", "Key", "Group"), names(df_links))]), ]
  models <- lapply(sensitivity, EvidenceResults)
  ids <- unique(c(df_primary$Variable, df_links$Variable, names(importance), unlist(lapply(models, "[[", "Variable"), use.names = FALSE)))
  if (is.null(variables)) variables <- ids
  if (!length(variables) || anyNA(variables) || anyDuplicated(variables)) stop("Supply unique features or evidence.")
  df_links <- df_links[df_links$Variable %in% variables, ]
  df_summary <- df_links %>%
    dplyr::group_by(.data$Variable) %>%
    dplyr::summarise(
      Terms = dplyr::n_distinct(.data$Type, .data$Term, .data$Source),
      Collections = dplyr::n_distinct(.data$Source, na.rm = TRUE),
      LeadingEdges = dplyr::n_distinct(.data$Term[.data$Type == "Leading edge"], .data$Source[.data$Type == "Leading edge"]),
      EnrichedSets = dplyr::n_distinct(.data$Term[.data$Type == "ORA"], .data$Source[.data$Type == "ORA"]),
      Sources = paste(unique(.data$Type), collapse = ", ")
    )
  df_table <- SetLinks(list(panel = variables), codebook)[c("Variable", "Label")] %>%
    dplyr::left_join(df_primary[, setdiff(names(df_primary), "Label"), drop = FALSE], by = "Variable", relationship = "one-to-one") %>%
    dplyr::left_join(df_summary, by = "Variable", relationship = "one-to-one")
  for (k in c("Terms", "Collections", "LeadingEdges", "EnrichedSets")) df_table[[k]][is.na(df_table[[k]])] <- 0L
  if (is.null(gsea)) df_table$LeadingEdges <- NA_integer_
  if (is.null(ora)) df_table$EnrichedSets <- NA_integer_
  df_table$TestStatus <- ifelse(!variables %in% df_primary$Variable, "Untested", "Unavailable")
  if ("FDR" %in% names(df_table)) {
    ok <- is.finite(df_table$FDR)
    df_table$TestStatus[ok] <- ifelse(df_table$FDR[ok] < cutoff, "Significant", "Nonsignificant")
  }
  if (!is.null(modules) && !is.null(links$Modules)) {
    df_info <- links$Modules
    if (anyDuplicated(df_info$Variable)) stop("Duplicate module assignments.")
    for (k in intersect(c("Module","Submodule","Hub","ModuleMembership","Connectivity"),names(df_info))) {
      df_table[[k]] <- df_info[[k]][match(variables,df_info$Variable)]
    }
  }
  for (k in names(signatures)) {
    df_weights <- signatures[[k]]$Loadings
    df_table[[paste0(k,"_Loadings")]] <- lapply(variables,function(v) {
      j <- which(df_weights$Variable==v)
      stats::setNames(df_weights$Loading[j],df_weights$Component[j])
    })
  }
  if (!is.null(importance)) df_table$Importance <- unname(importance[variables])
  df_agree <- dplyr::bind_rows(lapply(names(models), function(k) {
    df_model <- models[[k]]
    i <- match(variables, df_model$Variable)
    comparable <- !is.na(i)
    for (field in c("Outcome", "EffectScale", "Standardization", "ReferenceValue", "EventLevel", "ReferenceLevel")) {
      if (field %in% union(names(df_primary), names(df_model))) {
        if (!field %in% intersect(names(df_primary), names(df_model))) {
          comparable[] <- FALSE
        } else {
          left <- as.character(df_table[[field]])
          right <- as.character(df_model[[field]][i])
          comparable <- comparable & ((is.na(left) & is.na(right)) | (!is.na(left) & !is.na(right) & left == right))
        }
      }
    }
    if (!"Estimate" %in% intersect(names(df_model), names(df_primary))) stop("Models require Estimate.")
    null <- if ("ReferenceValue" %in% names(df_table)) df_table$ReferenceValue else 0
    estimate <- df_model$Estimate[i]
    tibble::tibble(
      Variable = variables, Model = k, Estimate = estimate, Comparable = comparable,
      Agreement = ifelse(comparable, sign(estimate - null) == sign(df_table$Estimate - null), NA)
    )
  }))
  if (nrow(df_agree)) {
    for (k in names(models)) {
      df_comparison <- df_agree[df_agree$Model == k, ]
      df_table[[paste0(k, "_Estimate")]] <- df_comparison$Estimate
      df_table[[paste0(k, "_Agreement")]] <- df_comparison$Agreement
    }
  }
  if (!is.null(tiers)) {
    tier <- tiers(df_table)
    if (length(tier) != nrow(df_table)) stop("Return one tier per variable.")
    df_table$Tier <- tier
  }
  network <- NULL
  if (nrow(df_links)) {
    df_plot <- df_links
    df_plot$Display <- ifelse(is.na(df_plot$Source), paste(df_plot$Type, df_plot$Term), paste(df_plot$Source, df_plot$Term))
    network <- PlotFeatureEvidence(
      df_plot, "Variable", "Display", "Type", codebook,
      utils::head(df_table$Variable[order(-df_table$Terms)], plot_n)
    )
  }
  list(
    EvidenceTable = df_table, Membership = df_links, Summary = df_summary, Agreement = df_agree,
    Network = network, Plots = list(Network = network$Plot), Diagnostics = list(
      Unmatched = setdiff(ids, variables),
      MissingPrimary = setdiff(variables, df_primary$Variable), Duplicates = sum(duplicates), Conflicts = df_conflicts
    ),
    Metadata = list(Cutoff = cutoff, Call = match.call())
  )
}
