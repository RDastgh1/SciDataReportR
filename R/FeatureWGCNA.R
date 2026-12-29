#' Build a weighted feature correlation network
#'
#' @description Group correlated features into modules using weighted gene co-expression
#' network analysis (WGCNA). Each module eigengene summarizes the
#' measurements for that module across samples.
#'
#' @param data A data frame with samples in rows and features in columns.
#' @param sample_id Optional unique sample ID column. Supply it to join eigengenes to clinical data.
#' @param variables Explicit feature columns to include.
#'   Ordered factors selected here use level ranks (1, 2, 3, ...).
#' @param network_type One of `"signed"`, `"unsigned"`, or `"signed_hybrid"`.
#' @param soft_power Optional soft-thresholding power.
#' @param sft_rsq Target scale-free topology fit for automatic power selection.
#' @param min_module_size Minimum dynamic-tree-cut module size.
#' @param deep_split Dynamic tree-cut sensitivity from 0 through 4.
#' @param merge_cut_height Eigengene dissimilarity for module merging when
#'   `n_modules = NULL`.
#' @param keep_tom Store the topological-overlap matrix.
#' @param seed Optional random seed.
#' @param n_modules Optional positive whole number of non-grey modules to return.
#'   `NULL` retains height-based merging. Otherwise, the dynamic tree cut runs
#'   first, then its non-grey eigengenes are clustered using Pearson
#'   dissimilarity (`1 - cor`) and average linkage and cut into `n_modules`
#'   groups. Grey remains unassigned and is not counted. If too few modules are
#'   detected, raise `deep_split` or lower `min_module_size`. Final groups use
#'   the standard WGCNA colors in decreasing size order (largest turquoise,
#'   second blue), with ties ordered by their alphabetically first original
#'   module color. `merge_cut_height` is ignored for this merging procedure.
#'
#' @return A `feature_wgcna_obj`. Use `fit$EigengeneData` for regression and plots.
#'   It contains one row per input sample and one column per non-grey module.
#'   `Scores` contains just those module values. `CombinedData` appends them
#'   to the input once. Submodule scores are available separately.
#'   If supplied, the sample ID is the first column with its original name and type.
#'   Otherwise rows follow input order and no ID is added. The original
#'   `fit$eigengenes` includes MEgrey when grey features are present.
#'   `fit$Submodules$EigengeneData` has the same layout for supported splits
#'   and is NULL when there are none. The object also contains module assignments, diagnostics,
#'   hub statistics, and the matrix used for fitting. `params$n_modules` stores
#'   the requested count (or `NULL`), and `n_modules` stores the final non-grey
#'   module count. Eigengenes and memberships reflect the final assignments.
#'   Plots contains SoftThreshold, Dendrogram, ModuleSummary, TOMHeatmap and Network.
#'   The heatmap shows up to 200 features ranked by absolute membership in tree order.
#'   The network shows up to 40 top features and their strongest positive TOM edges.
#'   Plotting limits do not change fitting. The full TOM is retained only on request.
#'
#' @references
#' `WGCNA` calculates the network and module eigengenes.
#' `dynamicTreeCut::cutreeDynamic()` identifies modules in the dendrogram.
#'
#' Langfelder P, Horvath S (2008). WGCNA: an R package for weighted
#' correlation network analysis. BMC Bioinformatics, 9, 559.
#' \doi{10.1186/1471-2105-9-559}
#'
#' Langfelder P, Zhang B, Horvath S (2016). dynamicTreeCut: Methods for
#' Detection of Clusters in Hierarchical Clustering Dendrograms. R package
#' version 1.63-1. \doi{10.32614/CRAN.package.dynamicTreeCut}
#'
#' @param ReturnCombinedData If TRUE, append scores to the original data in input order.
#'   Excluded rows retain NA scores. Existing columns are preserved. New names
#'   receive suffixes such as `_2` on conflict. See `ScoreNames` for the final names.
#'   FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
#' @export
#' @param AssessResolution,ResolutionSettings Compare dynamic cuts on the same participants. Supply rows of soft_power, min_module_size, deep_split and merge_cut_height. Omitted columns inherit primary values. ARI includes grey. No fixed module count is imposed on alternatives.
#' @param AnalyzeSubmodules,SubmoduleSelection Recompute topology within largest or named non-grey modules at the original power. Keep splits only with two or more assigned children.
#' @param SubmoduleMinSize,SubmoduleMinProportion Optional parent thresholds replacing largest selection.
#' @details Resolution contains Summary, Sizes and Correspondence. Fit is signed scale-free R squared. Each power shares its topology across cuts. Child networks recompute overlap using only parent neighbors. Submodules contains Status, Assignments, Eigengenes, Relationships and Hubs ranked by within-child adjacency sums. This is exploratory sensitivity analysis on the original sample.
#' @examples
#' \dontrun{
#' set.seed(104)
#' df_Panel <- as.data.frame(matrix(rnorm(3000), nrow = 60))
#' vars_Features <- names(df_Panel)
#' df_Panel$SampleID <- paste0("S", seq_len(nrow(df_Panel)))
#' fit <- WGCNA_CreateObject(df_Panel, vars_Features, sample_id = "SampleID",
#'   soft_power = 6, min_module_size = 5)
#' df_All <- fit$CombinedData
#' df_Eigengenes <- fit$EigengeneData
#' head(df_Eigengenes)
#' }
#' @seealso [WGCNA_PlotSoftThreshold()],
#'   [WGCNA_PlotDendrogram()],
#'   [WGCNA_PlotModuleTraitHeatmap()],
#'   [WGCNA_ComputeModuleFeatureSetEnrichment()]
WGCNA_CreateObject <- function(
    data,
    variables,
    sample_id = NULL,
    network_type = c("signed", "unsigned", "signed_hybrid"),
    soft_power = NULL,
    sft_rsq = 0.85,
    min_module_size = 30,
    deep_split = 2,
    merge_cut_height = 0.25,
    keep_tom = FALSE,
    seed = 23492L,
    n_modules = NULL, AssessResolution = FALSE, ResolutionSettings = NULL,
    AnalyzeSubmodules = FALSE, SubmoduleSelection = "largest",
    SubmoduleMinSize = NULL, SubmoduleMinProportion = NULL, ReturnCombinedData = TRUE
) {
  network_type <- match.arg(network_type)
  if (!requireNamespace("WGCNA", quietly = TRUE) || !requireNamespace("dynamicTreeCut", quietly = TRUE)) {
    stop("`WGCNA_CreateObject()` requires optional packages `WGCNA` and `dynamicTreeCut`.", call. = FALSE)
  }
  if (!is.data.frame(data) || missing(variables) || is.null(variables)) {
    stop("`data` must be a data frame and `variables` must explicitly name feature columns.", call. = FALSE)
  }
  variables <- as.character(variables)
  if (anyNA(variables) || any(!nzchar(variables)) || anyDuplicated(variables)) {
    stop("`variables` must contain unique, non-missing feature names.", call. = FALSE)
  }
  missing_vars <- setdiff(variables, names(data))
  if (length(missing_vars) > 0 || length(variables) < 3) {
    stop("`variables` must contain at least three columns present in `data`. Missing: ", paste(missing_vars, collapse = ", "), call. = FALSE)
  }
  if (!is.numeric(sft_rsq) || length(sft_rsq) != 1 || sft_rsq <= 0 || sft_rsq > 1 ||
      !is.numeric(min_module_size) || length(min_module_size) != 1 || min_module_size < 2 ||
      !is.numeric(deep_split) || length(deep_split) != 1 || !is.finite(deep_split) || deep_split != as.integer(deep_split) || !deep_split %in% 0:4 ||
      !is.numeric(merge_cut_height) || length(merge_cut_height) != 1 || merge_cut_height <= 0 || merge_cut_height >= 1) {
    stop("`sft_rsq`, `min_module_size`, `deep_split`, and `merge_cut_height` must be valid scalar WGCNA parameters.", call. = FALSE)
  }
  if (!is.null(soft_power) && (!is.numeric(soft_power) || length(soft_power) != 1 || !is.finite(soft_power) || soft_power <= 0)) {
    stop("`soft_power` must be NULL or a positive numeric value.", call. = FALSE)
  }
  if (!is.null(n_modules) && (!is.numeric(n_modules) || is.complex(n_modules) || length(n_modules) != 1 ||
      !is.finite(n_modules) || n_modules < 1 || n_modules != floor(n_modules))) {
    stop("`n_modules` must be NULL or a single finite positive whole number.", call. = FALSE)
  }
  dat_expr <- as.matrix(.ScoreOrdinals(data[variables], variables))
  if (!is.null(sample_id)) {
    if (!is.character(sample_id) || length(sample_id) != 1 || is.na(sample_id) || !nzchar(trimws(sample_id)) || sum(names(data) == sample_id) != 1L ||
        !is.atomic(data[[sample_id]]) || !is.null(dim(data[[sample_id]])) ||
        any(!nzchar(trimws(as.character(data[[sample_id]])))) || anyDuplicated(as.character(data[[sample_id]])) || anyNA(data[[sample_id]]) || anyDuplicated(data[[sample_id]])) {
      stop("`sample_id` must name a unique, non-missing column in `data`.", call. = FALSE)
    }
    if (sample_id %in% variables) stop("`sample_id` cannot also be a WGCNA feature.", call. = FALSE)
    attr(dat_expr, "sample_ids") <- as.character(data[[sample_id]])
  }
  storage.mode(dat_expr) <- "double"
  if (anyNA(dat_expr)) stop("WGCNA requires complete data in selected features; impute or remove missing values before fitting.", call. = FALSE)
  if (any(!is.finite(dat_expr))) stop("Selected feature values must be finite.", call. = FALSE)
  constant <- variables[vapply(seq_along(variables), function(i) stats::sd(dat_expr[, i]) == 0, logical(1))]
  if (length(constant) > 0) stop("WGCNA cannot use constant features: ", paste(constant, collapse = ", "), call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  wgcna_type <- c(signed = "signed", unsigned = "unsigned", signed_hybrid = "signed hybrid")[[network_type]]
  tom_type <- if (network_type == "unsigned") "unsigned" else "signed"
  invisible(utils::capture.output(suppressMessages(sft <- WGCNA::pickSoftThreshold(dat_expr, powerVector = 1:20, networkType = wgcna_type, RsquaredCut = sft_rsq, verbose = 0))))
  auto_selected <- is.null(soft_power)
  chosen_power <- if (auto_selected) sft$powerEstimate else soft_power
  if (is.na(chosen_power)) {
    chosen_power <- if (network_type == "unsigned") 6L else 12L
    warning("No soft-thresholding power reached the requested fit; using ", chosen_power, ". Review the SoftThreshold plot.", call. = FALSE)
  }
  invisible(utils::capture.output(suppressMessages({
    adjacency <- WGCNA::adjacency(dat_expr, power = chosen_power, type = wgcna_type)
    tom <- WGCNA::TOMsimilarity(adjacency, TOMType = tom_type, verbose = 0)
    dissimilarity <- 1 - tom
    feature_tree <- stats::hclust(stats::as.dist(dissimilarity), method = "average")
    dynamic <- dynamicTreeCut::cutreeDynamic(feature_tree, distM = dissimilarity, deepSplit = deep_split, pamRespectsDendro = FALSE, minClusterSize = min_module_size)
    if (is.null(n_modules)) {
      merged <- WGCNA::mergeCloseModules(dat_expr, WGCNA::labels2colors(dynamic), cutHeight = merge_cut_height, verbose = 0)
      module_colors <- merged$colors
    } else {
      module_colors <- WGCNA::labels2colors(dynamic)
      module_names <- sort(setdiff(unique(module_colors), "grey"))
      initial_count <- length(module_names)
      if (initial_count < n_modules) {
        stop("Dynamic tree cut produced ", initial_count, " non-grey modules, but `n_modules = ",
             n_modules, "` was requested. Raise `deep_split` or lower `min_module_size`.", call. = FALSE)
      }
      initial_eigengenes <- WGCNA::moduleEigengenes(dat_expr, module_colors, excludeGrey = TRUE)$eigengenes
      initial_eigengenes <- initial_eigengenes[, paste0("ME", module_names), drop = FALSE]
      if (initial_count == 1L) {
        module_groups <- stats::setNames(1L, module_names)
      } else {
        eigengene_dissimilarity <- 1 - stats::cor(initial_eigengenes)
        if (any(!is.finite(eigengene_dissimilarity))) {
          stop("Non-finite eigengene correlations prevent merging to `n_modules`.", call. = FALSE)
        }
        eigengene_tree <- stats::hclust(stats::as.dist(eigengene_dissimilarity), method = "average")
        module_groups <- stats::setNames(stats::cutree(eigengene_tree, k = n_modules), module_names)
      }
      initial_sizes <- table(module_colors)
      group_ids <- sort(unique(module_groups))
      group_sizes <- vapply(group_ids, function(group_id) {
        sum(initial_sizes[module_names[module_groups == group_id]])
      }, numeric(1))
      group_keys <- vapply(group_ids, function(group_id) {
        sort(module_names[module_groups == group_id])[1]
      }, character(1))
      group_order <- order(-group_sizes, group_keys)
      group_colors <- stats::setNames(WGCNA::labels2colors(seq_along(group_ids)), group_ids[group_order])
      assigned <- module_colors != "grey"
      module_colors[assigned] <- unname(group_colors[as.character(module_groups[module_colors[assigned]])])
    }
    eigengenes <- WGCNA::moduleEigengenes(dat_expr, module_colors)$eigengenes
    eigengenes <- eigengenes[, order(names(eigengenes)), drop = FALSE]
  })))
  module_membership <- stats::cor(dat_expr, eigengenes, use = "pairwise.complete.obs")
  own_me <- paste0("ME", module_colors)
  kme <- module_membership[cbind(seq_along(variables), match(own_me, colnames(module_membership)))]
  modules <- tibble::tibble(Variable = variables, Module = module_colors, ModuleMembership = as.numeric(kme))
  obj <- structure(list(modules = modules, module_sizes = table(module_colors), eigengenes = eigengenes,
                 soft_threshold = list(power = chosen_power, auto_selected = auto_selected, sft_rsq_target = sft_rsq, power_estimate = sft$powerEstimate, fit_indices = sft$fitIndices),
                 network_type = network_type, params = list(min_module_size = min_module_size, deep_split = deep_split, merge_cut_height = merge_cut_height, seed = seed, n_modules = n_modules),
                 n_modules = length(setdiff(unique(module_colors), "grey")),
                 datExpr = dat_expr, gene_tree = feature_tree, module_colors = module_colors,
                 tom = if (isTRUE(keep_tom)) tom else NULL), class = "feature_wgcna_obj")
  obj$Plots <- WGCNAPlots(obj, tom)
  if (AssessResolution) obj <- NetworkResolution(obj, ResolutionSettings, tom, wgcna_type, tom_type)
  if (AnalyzeSubmodules) obj <- NetworkChildren(obj, SubmoduleSelection, SubmoduleMinSize, SubmoduleMinProportion, wgcna_type, tom_type)
  # Keep native network names intact for module membership and dendrograms.
  df_Scores <- as.data.frame(obj$eigengenes[, colnames(obj$eigengenes) != "MEgrey", drop = FALSE])
  output <- .ScoreOutput(data, df_Scores, ReturnCombinedData)
  obj$ScoreNames <- output$ScoreNames
  obj$Diagnostics <- output$Diagnostics
  obj$Scores <- output$Scores
  obj["CombinedData"] <- list(output$CombinedData)
  obj$EigengeneData <- .WGCNAEigengeneData(obj$Scores, data, sample_id)
  if (!is.null(obj$Submodules$Eigengenes)) {
    children <- .ScoreOutput(data, obj$Submodules$Eigengenes, FALSE)
    obj$Submodules$ScoreNames <- children$ScoreNames
    obj$Submodules$EigengeneData <- .WGCNAEigengeneData(children$Scores, data, sample_id)
  }
  obj
}

#' @noRd
#' @export
BuildFeatureWGCNA <- function(
    data,
    variables,
    sample_id = NULL,
    network_type = c("signed", "unsigned", "signed_hybrid"),
    soft_power = NULL,
    sft_rsq = 0.85,
    min_module_size = 30,
    deep_split = 2,
    merge_cut_height = 0.25,
    keep_tom = FALSE,
    seed = 23492L,
    n_modules = NULL, AssessResolution = FALSE, ResolutionSettings = NULL,
    AnalyzeSubmodules = FALSE, SubmoduleSelection = "largest",
    SubmoduleMinSize = NULL, SubmoduleMinProportion = NULL, ReturnCombinedData = TRUE
) {
  lifecycle::deprecate_soft("22.0.0", "BuildFeatureWGCNA()", "WGCNA_CreateObject()")
  call <- match.call()
  call[[1L]] <- WGCNA_CreateObject
  eval.parent(call)
}

#' Plot feature WGCNA soft-threshold diagnostics
#'
#' @description Compare network fit and connectivity across candidate powers to help
#' choose the soft threshold for WGCNA.
#' @param wgcna_obj A fitted WGCNA object.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A ggplot object.
#' @export
#' @seealso [WGCNA_CreateObject()],
#'   [WGCNA_PlotDendrogram()]
#' @examples
#' \donttest{
#' set.seed(12)
#' df_Panel <- as.data.frame(matrix(rnorm(1200), nrow = 60))
#' vars_Panel <- names(df_Panel)
#' df_Panel[1:6] <- df_Panel[1:6] + rnorm(60, sd = 3)
#' fit <- WGCNA_CreateObject(df_Panel, vars_Panel, soft_power = 6,
#'   min_module_size = 4)
#' WGCNA_PlotSoftThreshold(fit)
#' }
WGCNA_PlotSoftThreshold <- function(wgcna_obj) {
  if (!inherits(wgcna_obj, "feature_wgcna_obj")) stop("`wgcna_obj` must be a `feature_wgcna_obj`.", call. = FALSE)
  fit <- wgcna_obj$soft_threshold$fit_indices
  df_plot <- dplyr::bind_rows(tibble::tibble(Power = fit$Power, Value = -sign(fit$slope) * fit$SFT.R.sq, Metric = "Scale-free topology fit"), tibble::tibble(Power = fit$Power, Value = fit$mean.k., Metric = "Mean connectivity"))
  ggplot2::ggplot(df_plot, ggplot2::aes(.data$Power, .data$Value, group = .data$Metric,
    text = FormatPlotTooltip(Metric = .data$Metric, Power = .data$Power, Value = .data$Value))) + ggplot2::geom_line() + ggplot2::geom_point() + ggplot2::facet_wrap(~Metric, scales = "free_y") + ggplot2::theme_minimal()
}


#' Plot feature module-trait associations
#'
#' @description Compare module associations across traits using an existing table of
#' effect estimates and adjusted p-values. Fit the models before calling
#' this function.
#' @param module_trait_obj A data frame with one row per module and trait. Supply
#'   Module, Trait, Effect and FDR. Use comparable effect estimates across cells.
#'   Previously saved `feature_module_trait_obj` objects are also accepted.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' For supported tile layers, ggiraph keeps labels aligned with cells. Other layouts use Plotly.
#'
#' @return A ggplot. Tile colour shows Effect and text shows the supplied FDR.
#' @examples
#' df_Results <- data.frame(Module = c("Blue", "Brown"), Trait = "Age",
#'   Effect = c(0.25, -0.12), FDR = c(0.02, 0.24))
#' WGCNA_PlotModuleTraitHeatmap(df_Results)
#' @export
#'
#' @section Reading the plot:
#' * **Rows** show modules.
#' * **Columns** show traits.
#' * **Color** shows the supplied effect estimate.
#' * **Shape and size** are fixed for the tiles. Numbers show FDR-adjusted p-values.
#' * **Missing cells**. A missing effect is grey. A missing FDR leaves the tile
#'   unlabelled.
#' @seealso [WGCNA_CreateObject()],
#'   [WGCNA_ComputeModuleFeatureSetEnrichment()]
WGCNA_PlotModuleTraitHeatmap <- function(module_trait_obj) {
  df_Results <- if (inherits(module_trait_obj, "feature_module_trait_obj")) module_trait_obj$results else module_trait_obj
  if (!is.data.frame(df_Results) || !all(c("Module", "Trait", "Effect", "FDR") %in% names(df_Results))) {
    stop("Supply Module, Trait, Effect and FDR columns.", call. = FALSE)
  }
  if (!is.numeric(df_Results$Effect) || !is.numeric(df_Results$FDR) ||
      any(df_Results$FDR < 0 | df_Results$FDR > 1, na.rm = TRUE)) {
    stop("Supply numeric effects and FDR values between 0 and 1.", call. = FALSE)
  }
  if (is.data.frame(module_trait_obj) && anyDuplicated(df_Results[c("Module", "Trait")])) {
    stop("Supply one row per module and trait.", call. = FALSE)
  }
  ggplot2::ggplot(df_Results, ggplot2::aes(.data$Trait, .data$Module, fill = .data$Effect,
    text = FormatPlotTooltip(Trait = .data$Trait, Module = .data$Module, Effect = .data$Effect, FDR = .data$FDR))) + ggplot2::geom_tile() + ggplot2::geom_text(ggplot2::aes(label = ifelse(is.na(.data$FDR), "", formatC(.data$FDR, digits = 2, format = "f"))), size = 3) + ggplot2::scale_fill_gradient2(na.value = "grey90") + ggplot2::theme_minimal()
}

WGCNAPlots <- function(obj, tom) {
  tree <- obj$gene_tree
  n <- length(tree$order)
  pos <- c(order(tree$order), numeric(n - 1L))
  height <- c(rep(0, n), tree$height)
  branches <- matrix(0, 3L * (n - 1L), 4L)
  for (i in seq_len(n - 1L)) {
    child <- tree$merge[i, ]
    idx <- ifelse(child < 0, -child, n + child)
    xx <- pos[idx]
    pos[n + i] <- mean(xx)
    h <- tree$height[i]
    branches[3L * i - 2:0, ] <- rbind(cbind(xx, height[idx], xx, h), c(xx[1], h, xx[2], h))
  }
  df_tree <- as.data.frame(branches)
  names(df_tree) <- c("X", "Y", "End", "Height")
  df_modules <- obj$modules
  df_modules$Order <- order(tree$order)
  module_points <- ggplot2::geom_point(data = df_modules,
    ggplot2::aes(.data$Order, 0, colour = .data$Module), shape = 15)
  module_points$mapping$text <- ggplot2::aes(text = FormatPlotTooltip(
    Feature = .data$Variable, Module = .data$Module, Membership = .data$ModuleMembership))$text
  dendro <- ggplot2::ggplot(df_tree) +
    ggplot2::geom_segment(ggplot2::aes(.data$X, .data$Y, xend = .data$End, yend = .data$Height)) +
    module_points +
    ggplot2::scale_colour_identity() + ggplot2::labs(x = "Feature order", y = "Dissimilarity") +
    ggplot2::theme_minimal()
  sizes <- ggplot2::ggplot(df_modules, ggplot2::aes(.data$Module, fill = .data$Module)) +
    ggplot2::geom_bar() + ggplot2::scale_fill_identity() + ggplot2::coord_flip() +
    ggplot2::labs(y = "Features") + ggplot2::theme_minimal()
  ranked <- order(df_modules$Module == "grey", -abs(df_modules$ModuleMembership), na.last = TRUE)
  idx <- utils::head(ranked, 200L)
  idx <- idx[order(df_modules$Order[idx])]
  df_tom <- expand.grid(Row = seq_along(idx), Column = seq_along(idx))
  df_tom$TOM <- as.vector(tom[idx, idx])
  df_tom$HoverText <- FormatPlotTooltip(
    Feature = df_modules$Variable[idx[df_tom$Row]], Partner = df_modules$Variable[idx[df_tom$Column]],
    `Topological overlap` = df_tom$TOM)
  heat <- ggplot2::ggplot(df_tom, ggplot2::aes(.data$Row, .data$Column, fill = .data$TOM,
    text = .data$HoverText)) +
    ggplot2::geom_raster() + ggplot2::scale_fill_viridis_c() + ggplot2::coord_equal() +
    ggplot2::labs(x = "Feature order", y = "Feature order") + ggplot2::theme_minimal()
  idx <- utils::head(ranked, 40L)
  idx <- idx[order(df_modules$Module[idx])]
  df_nodes <- df_modules[idx, ]
  theta <- 2 * pi * seq_along(idx) / length(idx)
  df_nodes$X <- cos(theta)
  df_nodes$Y <- sin(theta)
  mat <- tom[idx, idx]
  pairs <- which(upper.tri(mat) & mat > 0, arr.ind = TRUE)
  pairs <- pairs[utils::head(order(mat[pairs], decreasing = TRUE), 2L * length(idx)), , drop = FALSE]
  df_edges <- data.frame(X = df_nodes$X[pairs[, 1]], Y = df_nodes$Y[pairs[, 1]],
                         EndX = df_nodes$X[pairs[, 2]], EndY = df_nodes$Y[pairs[, 2]], TOM = mat[pairs])
  df_nodes$HoverText <- FormatPlotTooltip(Feature = df_nodes$Variable, Module = df_nodes$Module,
                                          Membership = df_nodes$ModuleMembership)
  df_edges$HoverText <- FormatPlotTooltip(From = df_nodes$Variable[pairs[, 1]],
    To = df_nodes$Variable[pairs[, 2]], `Topological overlap` = df_edges$TOM)
  network <- ggplot2::ggplot(df_nodes, ggplot2::aes(.data$X, .data$Y, text = .data$HoverText)) +
    ggplot2::geom_segment(data = df_edges, ggplot2::aes(xend = .data$EndX, yend = .data$EndY, alpha = .data$TOM)) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$Module), size = 3) +
    ggplot2::scale_colour_identity() + ggplot2::coord_equal() + ggplot2::theme_void()
  list(SoftThreshold = WGCNA_PlotSoftThreshold(obj) +
         ggplot2::geom_vline(xintercept = obj$soft_threshold$power, linetype = 2),
       Dendrogram = dendro, ModuleSummary = sizes, TOMHeatmap = heat, Network = network)
}

#' Plot a feature WGCNA dendrogram
#'
#' @description Inspect how features cluster together in the network. The color below
#' each feature identifies its assigned module. Grey indicates unassigned
#' features.
#' @param wgcna_obj A `feature_wgcna_obj`.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return Invisibly returns `wgcna_obj` after drawing base graphics.
#'
#' @references
#' `WGCNA::plotDendroAndColors()` draws the dendrogram and module
#' assignments.
#'
#' Langfelder P, Horvath S (2008). WGCNA: an R package for weighted
#' correlation network analysis. BMC Bioinformatics, 9, 559.
#' \doi{10.1186/1471-2105-9-559}
#'
#' @export
#' @seealso [WGCNA_CreateObject()],
#'   [WGCNA_PlotSoftThreshold()]
#' @examples
#' \donttest{
#' set.seed(12)
#' df_Panel <- as.data.frame(matrix(rnorm(1200), nrow = 60))
#' vars_Panel <- names(df_Panel)
#' df_Panel[1:6] <- df_Panel[1:6] + rnorm(60, sd = 3)
#' fit <- WGCNA_CreateObject(df_Panel, vars_Panel, soft_power = 6,
#'   min_module_size = 4)
#' WGCNA_PlotDendrogram(fit)
#' }
WGCNA_PlotDendrogram <- function(wgcna_obj) {
  if (!inherits(wgcna_obj, "feature_wgcna_obj") || !requireNamespace("WGCNA", quietly = TRUE)) stop("A `feature_wgcna_obj` and `WGCNA` are required.", call. = FALSE)
  WGCNA::plotDendroAndColors(wgcna_obj$gene_tree, wgcna_obj$module_colors,
    groupLabels = "Module", dendroLabels = FALSE, addGuide = TRUE,
    guideCount = min(50L, length(wgcna_obj$gene_tree$order)), hang = 0.03)
  invisible(wgcna_obj)
}

.WGCNAEigengeneData <- function(eigengenes, data, sample_id) {

  df_Scores <- as.data.frame(eigengenes)
  if (is.null(sample_id)) return(df_Scores)

  df_Scores[[sample_id]] <- data[[sample_id]]
  df_Scores[c(sample_id, setdiff(names(df_Scores), sample_id))]
}
