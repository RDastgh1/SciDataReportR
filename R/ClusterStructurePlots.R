# Internal builders share the comparison's labels, thresholds, and node layout.
.StructureValidatePlotOptions <- function(labels, variable_groups, edge_threshold) {
  if (!is.character(labels) || length(labels) != 2L || anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("`labels` must contain two distinct non-empty names.", call. = FALSE)
  }
  if (!is.null(variable_groups) && (!is.character(variable_groups) || is.null(names(variable_groups)) ||
      anyNA(names(variable_groups)) || any(!nzchar(names(variable_groups))) || anyDuplicated(names(variable_groups)))) {
    stop("`variable_groups` must be a named character vector with unique variable names.", call. = FALSE)
  }
  if (!is.numeric(edge_threshold) || length(edge_threshold) != 1L || !is.finite(edge_threshold) || edge_threshold < 0) {
    stop("`edge_threshold` must be a non-negative finite number.", call. = FALSE)
  }
}

.StructurePlotContext <- function(x, res = x, labels = c("Reference", "Comparison"),
                                  variable_groups = NULL, edge_threshold = 0.1,
                                  title = NULL) {
  vars_Used <- x$variables %||% unique(c(res$edges$Var1, res$edges$Var2))
  variable_labels <- x$variable_labels
  display <- unname(variable_labels[vars_Used])
  if (is.null(variable_labels)) display <- vars_Used
  display[is.na(display) | !nzchar(display)] <- vars_Used[is.na(display) | !nzchar(display)]
  df_Nodes <- data.frame(Variable = vars_Used, Label = display, stringsAsFactors = FALSE)
  if (!is.null(variable_groups)) {
    df_Nodes$Group <- unname(variable_groups[df_Nodes$Variable])
    df_Nodes$Group[is.na(df_Nodes$Group) | !nzchar(df_Nodes$Group)] <- "Unassigned"
    df_Nodes <- df_Nodes[order(df_Nodes$Group, match(df_Nodes$Variable, vars_Used)), , drop = FALSE]
  }
  angles <- pi / 2 - 2 * pi * (seq_len(nrow(df_Nodes)) - 1) / nrow(df_Nodes)
  df_Nodes$x <- cos(angles)
  df_Nodes$y <- sin(angles)
  df_Edges <- res$edges
  first <- match(df_Edges$Var1, df_Nodes$Variable)
  second <- match(df_Edges$Var2, df_Nodes$Variable)
  df_Edges$x <- df_Nodes$x[first]; df_Edges$y <- df_Nodes$y[first]
  df_Edges$xend <- df_Nodes$x[second]; df_Edges$yend <- df_Nodes$y[second]
  df_Edges$Pair <- paste(df_Nodes$Label[first], df_Nodes$Label[second], sep = " \u2013 ")
  df_Edges$HoverText <- FormatPlotTooltip(Pair = df_Edges$Pair,
    Reference = df_Edges$PcorA, Comparison = df_Edges$PcorB,
    Difference = df_Edges$PcorDiff, `Holm-adjusted p` = df_Edges$P_Holm)
  df_Nodes$HoverText <- FormatPlotTooltip(Variable = df_Nodes$Label, Group = df_Nodes[["Group"]])
  list(edges = df_Edges, nodes = df_Nodes, labels = labels,
       alpha = x$policy$alpha %||% 0.05, delta = (res$no_shift %||% x$no_shift)$delta %||% 0,
       grouped = !is.null(variable_groups), edge_threshold = edge_threshold, title = title)
}

.StructureHeatmap <- function(ctx) {
  df_Edges <- ctx$edges
  df_Edges$Var1 <- ctx$nodes$Label[match(df_Edges$Var1, ctx$nodes$Variable)]
  df_Edges$Var2 <- ctx$nodes$Label[match(df_Edges$Var2, ctx$nodes$Variable)]
  df_Edges$Mark <- ifelse(df_Edges$Meaningful %in% TRUE, "*", ifelse(df_Edges$P_Holm < ctx$alpha, ".", ""))
  df_Reverse <- df_Edges; df_Reverse$Var1 <- df_Edges$Var2; df_Reverse$Var2 <- df_Edges$Var1
  ggplot2::ggplot(rbind(df_Edges, df_Reverse), ggplot2::aes(.data$Var1, .data$Var2, fill = .data$PcorDiff, text = .data$HoverText)) +
    ggplot2::geom_tile(colour = "white") + ggplot2::geom_text(ggplot2::aes(label = .data$Mark), size = 5) +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
      limits = c(-1, 1), oob = scales::squish) +
    ggplot2::theme_bw(base_size = 12) + ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      plot.caption = ggplot2::element_text(hjust = 0), plot.caption.position = "plot") +
    ggplot2::labs(x = NULL, y = NULL, title = ctx$title %||% "Marker relationship differences",
      fill = paste0("Difference in partial correlation (", ctx$labels[1], " - ", ctx$labels[2], ")"),
      caption = sprintf("* Holm P < %.2g and |difference| > %.3f\n. Holm P < %.2g only",
                        ctx$alpha, ctx$delta, ctx$alpha))
}

.StructurePairLabels <- function(df_Edges) {
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggrepel::geom_text_repel(data = df_Edges, ggplot2::aes(label = .data$Pair), size = 3, na.rm = TRUE)
  } else {
    ggplot2::geom_text(data = df_Edges, ggplot2::aes(label = .data$Pair), size = 3, check_overlap = TRUE, na.rm = TRUE)
  }
}

.StructureAgreement <- function(ctx) {
  df_Edges <- ctx$edges
  df_Edges$Highlighted <- df_Edges$Meaningful %in% TRUE
  vals <- c(df_Edges$PcorA, df_Edges$PcorB)
  lim <- max(abs(vals[is.finite(vals)]), 0.01)
  ggplot2::ggplot(df_Edges, ggplot2::aes(.data$PcorA, .data$PcorB, text = .data$HoverText)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$Highlighted, size = .data$Highlighted), na.rm = TRUE) +
    .StructurePairLabels(df_Edges[df_Edges$Highlighted, , drop = FALSE]) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "grey55", `TRUE` = "#B2182B"), guide = "none") +
    ggplot2::scale_size_manual(values = c(`FALSE` = 2, `TRUE` = 3.5), guide = "none") +
    ggplot2::coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) + ggplot2::theme_bw() +
    ggplot2::labs(x = paste(ctx$labels[1], "partial r"), y = paste(ctx$labels[2], "partial r"), title = ctx$title %||% "Agreement")
}

.StructureNetwork <- function(ctx, side_by_side = FALSE) {
  df_Nodes <- ctx$nodes
  df_Edges <- ctx$edges
  if (side_by_side) {
    df_Edges <- rbind(transform(df_Edges, Value = df_Edges$PcorA, Cohort = ctx$labels[1]),
                      transform(df_Edges, Value = df_Edges$PcorB, Cohort = ctx$labels[2]))
    df_Edges <- df_Edges[is.finite(df_Edges$Value) & abs(df_Edges$Value) > ctx$edge_threshold, , drop = FALSE]
    df_Edges$Cohort <- factor(df_Edges$Cohort, levels = ctx$labels)
    df_Nodes <- rbind(transform(df_Nodes, Cohort = ctx$labels[1]), transform(df_Nodes, Cohort = ctx$labels[2]))
    df_Nodes$Cohort <- factor(df_Nodes$Cohort, levels = ctx$labels)
  } else {
    df_Edges$Value <- df_Edges$PcorDiff
    df_Edges <- df_Edges[df_Edges$Meaningful %in% TRUE & is.finite(df_Edges$Value), , drop = FALSE]
  }
  p <- ggplot2::ggplot(mapping = ggplot2::aes(text = .data$HoverText)) +
    ggplot2::geom_segment(data = df_Edges, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend,
      colour = .data$Value, linewidth = abs(.data$Value))) +
    ggplot2::scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
      limits = c(-1, 1), oob = scales::squish, name = "Partial r") +
    ggplot2::scale_linewidth_continuous(name = "|Partial r|")
  if (ctx$grouped) {
    p <- p + ggplot2::geom_point(data = df_Nodes, ggplot2::aes(.data$x, .data$y, fill = .data$Group), shape = 21, size = 4) +
      ggplot2::scale_fill_manual(values = rep_len(SciDataPalette(names = FALSE), length(unique(df_Nodes$Group))), name = "Group")
  } else {
    p <- p + ggplot2::geom_point(data = df_Nodes, ggplot2::aes(.data$x, .data$y), colour = "#0B1F5E", size = 4)
  }
  p <- p + ggplot2::geom_text(data = df_Nodes, ggplot2::aes(x = 1.16 * .data$x, y = 1.16 * .data$y, label = .data$Label), size = 3) +
    ggplot2::coord_equal(xlim = c(-1.5, 1.5), ylim = c(-1.5, 1.5), clip = "off") + ggplot2::theme_void() +
    ggplot2::labs(title = ctx$title %||% if (side_by_side) "Networks" else "Network differences")
  if (side_by_side) p <- p + ggplot2::facet_wrap(~Cohort)
  if (!side_by_side && nrow(df_Edges) == 0L) p <- p + ggplot2::annotate("text", x = 0, y = 0, label = "No meaningful differences")
  p
}

.StructureVolcano <- function(ctx) {
  df_Edges <- ctx$edges
  df_Edges$Highlighted <- df_Edges$Meaningful %in% TRUE
  df_Edges$LogP <- -log10(pmax(df_Edges$P_Holm, .Machine$double.xmin))
  ggplot2::ggplot(df_Edges, ggplot2::aes(.data$PcorDiff, .data$LogP, text = .data$HoverText)) +
    ggplot2::geom_vline(xintercept = c(-ctx$delta, ctx$delta), linetype = 2) +
    ggplot2::geom_hline(yintercept = -log10(ctx$alpha), linetype = 2) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$Highlighted, size = .data$Highlighted), na.rm = TRUE) +
    .StructurePairLabels(df_Edges[df_Edges$Highlighted, , drop = FALSE]) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "grey55", `TRUE` = "#B2182B"), guide = "none") +
    ggplot2::scale_size_manual(values = c(`FALSE` = 2, `TRUE` = 3.5), guide = "none") +
    ggplot2::theme_bw() + ggplot2::labs(x = paste(ctx$labels, collapse = " - "), y = "-log10(Holm P)", title = ctx$title %||% "Edge differences")
}

.StructureAttachPlots <- function(x, labels = c("Reference", "Comparison"), variable_groups = NULL, edge_threshold = 0.1) {
  Build <- function(res, title = NULL) {
    builders <- list(Heatmap = .StructureHeatmap, Agreement = .StructureAgreement,
      DifferenceNetwork = function(ctx) .StructureNetwork(ctx),
      SideBySideNetwork = function(ctx) .StructureNetwork(ctx, side_by_side = TRUE), Volcano = .StructureVolcano)
    lapply(names(builders), function(name) {
      tryCatch(builders[[name]](.StructurePlotContext(x, res, labels, variable_groups, edge_threshold, title)),
        error = function(e) { warning("Could not build ", name, " plot: ", conditionMessage(e), call. = FALSE); NULL })
    }) %>% stats::setNames(names(builders))
  }
  x$plots <- Build(x)
  if (length(x$by_cluster)) {
    for (k in names(x$by_cluster)) x$by_cluster[[k]]$plots <- Build(x$by_cluster[[k]], paste("Cluster", k))
  }
  x
}
