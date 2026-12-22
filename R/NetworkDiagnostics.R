NetworkTopology <- function(x, power, type, tom_type) {
  adjacency <- WGCNA::adjacency(x, power = power, type = type)
  tom <- WGCNA::TOMsimilarity(adjacency, TOMType = tom_type, verbose = 0)
  list(tree = stats::hclust(stats::as.dist(1 - tom), method = "average"), tom = tom, adjacency = adjacency)
}

NetworkCut <- function(x, net, settings) {
  dynamic <- dynamicTreeCut::cutreeDynamic(net$tree,
    distM = 1 - net$tom, deepSplit = settings$deep_split,
    pamRespectsDendro = FALSE, minClusterSize = settings$min_module_size, verbose = 0
  )
  colors <- WGCNA::labels2colors(dynamic)
  before <- length(setdiff(unique(colors), "grey"))
  if (before > 1) colors <- WGCNA::mergeCloseModules(x, colors, cutHeight = settings$merge_cut_height, verbose = 0)$colors
  list(before = before, colors = colors, mes = WGCNA::moduleEigengenes(x, colors)$eigengenes)
}

NetworkResolution <- function(obj, settings, tom, type, tom_type) {
  if (!requireNamespace("mclust", quietly = TRUE)) stop("Install mclust for adjusted Rand indices.")
  power <- obj$soft_threshold$power
  x <- obj$datExpr
  if (is.null(settings)) settings <- data.frame(soft_power = unique(c(power, power + 2)))
  params <- c("deep_split", "merge_cut_height", "min_module_size")
  if (!is.data.frame(settings) || !nrow(settings) || !all(names(settings) %in% c(params, "soft_power"))) stop("Invalid resolution settings.")
  for (p in setdiff(params, names(settings))) settings[[p]] <- obj$params[[p]]
  if (!"soft_power" %in% names(settings)) settings$soft_power <- power
  settings$Power <- settings$soft_power
  settings$Power[is.na(settings$Power)] <- power
  if (any(!is.finite(as.matrix(settings[setdiff(names(settings), "soft_power")]))) ||
    any(settings$Power <= 0 | !settings$deep_split %in% 0:4 | settings$merge_cut_height <= 0 | settings$merge_cut_height >= 1 | settings$min_module_size < 2 | settings$min_module_size %% 1 != 0)) {
    stop("Invalid resolution parameters.")
  }
  indices <- obj$soft_threshold$fit_indices
  extra <- setdiff(settings$Power, indices$Power)
  if (length(extra)) indices <- rbind(indices, WGCNA::pickSoftThreshold(x, powerVector = extra, networkType = type, verbose = 0)$fitIndices)
  rows <- correspondence <- sizes <- list()
  for (p in unique(settings$Power)) {
    net <- if (p == power) list(tree = obj$gene_tree, tom = tom) else NetworkTopology(x, p, type, tom_type)
    for (i in which(settings$Power == p)) {
      spec <- settings[i, , drop = FALSE]
      fit <- NetworkCut(x, net, spec)
      colors <- fit$colors
      counts <- table(colors[colors != "grey"])
      tab <- table(Primary = obj$module_colors, Alternative = colors)
      id <- paste0(i, " (power ", p, ", min ", spec$min_module_size, ", split ", spec$deep_split, ", merge ", spec$merge_cut_height, ")")
      correspondence[[i]] <- data.frame(Setting = id, as.data.frame(tab))
      sizes[[i]] <- data.frame(Setting = rep(id, length(counts)), Module = names(counts), Size = as.numeric(counts))
      idx <- match(p, indices$Power)
      ari <- mclust::adjustedRandIndex(obj$module_colors, colors)
      if (!is.finite(ari) && all(rowSums(tab > 0) == 1) && all(colSums(tab > 0) == 1)) ari <- 1
      rows[[i]] <- tibble::tibble(
        Setting = id, spec, Fit = -sign(indices$slope[idx]) * indices$SFT.R.sq[idx],
        RSquared = indices$SFT.R.sq[idx], MeanConnectivity = indices$mean.k.[idx],
        Before = fit$before, After = length(counts), Sizes = list(counts), Unassigned = sum(colors == "grey"),
        PercentUnassigned = 100 * mean(colors == "grey"), Largest = max(c(0, counts)) / length(colors),
        ARI = ari, Assignments = list(stats::setNames(colors, colnames(x))), EigengeneCorrelations = list(stats::cor(obj$eigengenes, fit$mes))
      )
    }
  }
  df_summary <- dplyr::bind_rows(rows)
  df_maps <- dplyr::bind_rows(correspondence)
  df_sizes <- dplyr::bind_rows(sizes)
  obj$Resolution <- list(Summary = df_summary, Correspondence = df_maps, Sizes = df_sizes)
  obj$Plots$ModuleCount <- ggplot2::ggplot(df_summary, ggplot2::aes(.data$After, .data$Setting)) +
    ggplot2::geom_point() +
    ggplot2::theme_bw()
  obj$Plots$ModuleSizes <- ggplot2::ggplot(df_sizes, ggplot2::aes(.data$Size, .data$Setting)) +
    ggplot2::geom_point() +
    ggplot2::theme_bw()
  obj$Plots$Agreement <- ggplot2::ggplot(df_summary, ggplot2::aes(.data$ARI, .data$Setting)) +
    ggplot2::geom_point() +
    ggplot2::theme_bw()
  obj$Plots$Correspondence <- ggplot2::ggplot(df_maps, ggplot2::aes(.data$Primary, .data$Alternative, fill = .data$Freq)) +
    ggplot2::geom_tile() +
    ggplot2::facet_wrap(~Setting) +
    ggplot2::theme_bw()
  obj$Plots$Connectivity <- ggplot2::ggplot(df_summary, ggplot2::aes(.data$MeanConnectivity, .data$Fit, colour = .data$Power)) +
    ggplot2::geom_point() +
    ggplot2::theme_bw()
  obj
}

NetworkChildren <- function(obj, selection, min_size, min_prop, type, tom_type) {
  if (!is.null(min_prop) && (!is.finite(min_prop) || min_prop < 0 || min_prop > 1)) stop("Invalid parent proportion.")
  if (!is.null(min_size) && (!is.finite(min_size) || min_size < 1 || min_size %% 1 != 0)) stop("Invalid parent size.")
  counts <- obj$module_sizes
  counts <- counts[names(counts) != "grey"]
  if (identical(selection, "largest")) selection <- if (is.null(min_size) && is.null(min_prop)) names(counts)[which.max(counts)] else names(counts)
  if (!all(selection %in% names(counts))) stop("Unknown parent module.")
  if (!is.null(min_size)) selection <- selection[counts[selection] >= min_size]
  if (!is.null(min_prop)) selection <- selection[counts[selection] / ncol(obj$datExpr) >= min_prop]
  out <- list(Status = stats::setNames(rep("No supported split", length(selection)), selection))
  for (parent in selection) {
    x <- obj$datExpr[, obj$module_colors == parent, drop = FALSE]
    if (ncol(x) < 2 * obj$params$min_module_size) next
    net <- NetworkTopology(x, obj$soft_threshold$power, type, tom_type)
    fit <- NetworkCut(x, net, obj$params)
    colors <- fit$colors
    children <- setdiff(unique(colors), "grey")
    if (length(children) < 2) next
    out$Status[parent] <- "Split"
    mes <- fit$mes[, paste0("ME", children), drop = FALSE]
    names(mes) <- paste0("ME", parent, "_", children)
    out$Eigengenes <- if (is.null(out$Eigengenes)) mes else cbind(out$Eigengenes, mes)
    out$Relationships <- dplyr::bind_rows(out$Relationships, data.frame(
      Parent = parent, Submodule = paste(parent, children, sep = "_"),
      Correlation = as.numeric(stats::cor(obj$eigengenes[[paste0("ME", parent)]], mes))
    ))
    diag(net$adjacency) <- 0
    df_members <- data.frame(
      Variable = colnames(x), Parent = parent, Module = colors, Submodule = paste(parent, colors, sep = "_"),
      ModuleMembership = stats::cor(x, fit$mes)[cbind(seq_len(ncol(x)), match(paste0("ME", colors), names(fit$mes)))],
      Connectivity = rowSums(net$adjacency * outer(colors, colors, "=="))
    )
    out$Assignments <- dplyr::bind_rows(out$Assignments, df_members)
    out$Hubs <- dplyr::bind_rows(out$Hubs, df_members %>% dplyr::filter(.data$Module != "grey") %>% dplyr::group_by(.data$Submodule) %>% dplyr::slice_max(.data$Connectivity, n = 1) %>% dplyr::ungroup())
    child <- obj
    child$gene_tree <- net$tree
    child$modules <- df_members
    obj$Plots$Submodules[[parent]] <- WGCNAPlots(child, net$tom)[c("Dendrogram", "Network")]
  }
  obj$Submodules <- out
  obj
}
