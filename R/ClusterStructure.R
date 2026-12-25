#' Correlation and partial-correlation network for one group
#' @param X Numeric matrix, rows are people.
#' @param method Correlation method passed to [stats::cor()].
#' @return List with `cor` and `pcor` matrices (NA when the correlation matrix
#'   cannot be inverted even after a small ridge).
#' @noRd
.StructureNet <- function(X, method = "spearman") {
  # With complete data, Spearman is Pearson on column ranks. Ranking each column
  # once gives the same matrix as cor(method = "spearman", use = "pairwise"),
  # which re-ranks every pair of columns separately and dominated the cost of
  # the no-shift splits and permutations.
  r <- if (identical(method, "spearman") && nrow(X) > 1L && !anyNA(X)) {
    suppressWarnings(stats::cor(apply(X, 2, rank)))
  } else {
    suppressWarnings(stats::cor(X, method = method, use = "pairwise.complete.obs"))
  }
  if (anyNA(r)) return(list(cor = r, pcor = r * NA_real_))
  inv <- tryCatch(solve(r), error = function(e) NULL)
  if (is.null(inv)) {
    inv <- tryCatch(solve(r + diag(1e-6, nrow(r))), error = function(e) NULL)
    if (is.null(inv)) return(list(cor = r, pcor = r * NA_real_))
  }
  pc <- -stats::cov2cor(inv)
  diag(pc) <- 1
  dimnames(pc) <- dimnames(r)
  list(cor = r, pcor = pc)
}

#' Edge differences between two groups' networks
#' @noRd
.StructureStats <- function(X, g, ut, method) {
  a <- .StructureNet(X[g, , drop = FALSE], method)
  b <- .StructureNet(X[!g, , drop = FALSE], method)
  dp <- (a$pcor - b$pcor)[ut]
  list(M = if (all(is.na(dp))) NA_real_ else max(abs(dp), na.rm = TRUE),
       S = sum(abs(a$pcor[ut])) - sum(abs(b$pcor[ut])),
       dp = dp, dc = (a$cor - b$cor)[ut], a = a, b = b)
}

#' No-shift range for network differences
#'
#' Repeatedly splits one reference group at random into two parts in the same
#' size ratio as the comparison (A vs B) and records the largest edge
#' difference. Because each split is smaller than the real groups, the range
#' is conservative (wider than the true no-shift range).
#' @param X Reference matrix (training people).
#' @param n_a,n_b Sizes of the real comparison groups (set the split ratio).
#' @param n_splits Number of random splits.
#' @param probs Quantile of the no-shift maximum used as the effect threshold.
#' @return List with `M` (no-shift maxima), `edge_q` (per-edge quantile of the
#'   absolute difference), `delta` (threshold), and split sizes.
#' @noRd
.StructureNoShift <- function(X, n_a = NULL, n_b = NULL, n_splits = 200L, probs = 0.95,
                              method = "spearman", seed = 23492L) {
  n <- nrow(X)
  share_b <- if (is.null(n_a) || is.null(n_b)) 0.5 else n_b / (n_a + n_b)
  size_b <- max(2L, min(n - 2L, round(n * share_b)))
  ut <- upper.tri(diag(ncol(X)))
  res <- .WithSeed(seed, replicate(n_splits, {
    g <- rep(TRUE, n); g[sample.int(n, size_b)] <- FALSE
    abs(.StructureStats(X, g, ut, method)$dp)
  }))
  res <- matrix(res, ncol = n_splits)
  M <- apply(res, 2, function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE))
  list(M = M,
       edge_q = apply(res, 1, stats::quantile, probs = probs, na.rm = TRUE, names = FALSE),
       delta = as.numeric(stats::quantile(M, probs, na.rm = TRUE)),
       probs = probs, size_a = n - size_b, size_b = size_b, n_splits = n_splits)
}

#' Run code with a local seed, restoring the caller's RNG state
#' @noRd
.WithSeed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

#' Permutation network comparison between two groups
#'
#' Network Comparison Test-style permutation test (van Borkulo et al., 2023)
#' on correlation-implied partial correlations.
#' @param A,B Numeric matrices or data frames with the same columns.
#' @param n_perm Number of label permutations.
#' @param delta Effect threshold: an edge is `Meaningful` when its Holm p is
#'   below `alpha` and its absolute partial-correlation difference exceeds it.
#' @return List with `global` and `edges` tibbles.
#' @noRd
.StructureCompare <- function(A, B, n_perm = 2000L, delta = 0, alpha = 0.05,
                              method = "spearman", seed = 23492L) {
  vars <- colnames(A)
  # Pool within-group ranks (scaled to 0-1) so a level or scale difference
  # between the groups cannot leak into the permutation null: the test is
  # about relationships only. Spearman correlations of each group are
  # unchanged by this. Training-scale scoring in Cluster_Project() is not.
  WithinRank <- function(M) apply(as.matrix(M), 2, function(x) rank(x, na.last = "keep") / (sum(!is.na(x)) + 1))
  X <- rbind(WithinRank(A), WithinRank(B))
  colnames(X) <- vars
  g <- rep(c(TRUE, FALSE), c(nrow(A), nrow(B)))
  ut <- upper.tri(diag(length(vars)))
  obs <- .StructureStats(X, g, ut, method)
  perm <- .WithSeed(seed, replicate(n_perm, {
    s <- .StructureStats(X, sample(g), ut, method); c(s$M, s$S, s$dp)
  }))
  perm <- matrix(perm, ncol = n_perm)
  pairs <- which(ut, arr.ind = TRUE)
  p_edge <- (1 + rowSums(abs(perm[-(1:2), , drop = FALSE]) >= abs(obs$dp), na.rm = TRUE)) / (n_perm + 1)
  edges <- tibble::tibble(
    Var1 = vars[pairs[, 1]], Var2 = vars[pairs[, 2]],
    CorA = obs$a$cor[ut], CorB = obs$b$cor[ut], CorDiff = obs$dc,
    PcorA = obs$a$pcor[ut], PcorB = obs$b$pcor[ut], PcorDiff = obs$dp,
    P = p_edge)
  edges$P_Holm <- stats::p.adjust(edges$P, "holm")
  edges$Meaningful <- edges$P_Holm < alpha & abs(edges$PcorDiff) > delta
  edges <- edges[order(-abs(edges$PcorDiff)), , drop = FALSE]
  global <- tibble::tibble(
    Test = c("Global structure (max |partial r difference|)",
             "Global strength (sum |partial r|, A - B)"),
    Statistic = c(obs$M, obs$S),
    P = c((1 + sum(perm[1, ] >= obs$M, na.rm = TRUE)) / (n_perm + 1),
          (1 + sum(abs(perm[2, ]) >= abs(obs$S), na.rm = TRUE)) / (n_perm + 1)),
    nA = nrow(A), nB = nrow(B),
    PResolution = 1 / (n_perm + 1), NResamples = as.integer(n_perm))
  holm_floor <- nrow(edges) / (n_perm + 1)
  list(global = global, edges = edges,
       holm_floor = holm_floor, holm_floor_blocks = holm_floor >= alpha)
}

#' Compare marker structure between a cluster model's training data and new data
#'
#' Asks whether markers **relate** to each other the same way in two groups,
#' separately from whether their **levels** differ. Correlations do not change
#' when a marker is shifted or rescaled, so the result is the same whether
#' the data are on the training scale or their own; this is why the test can
#' catch differences that the distance-based projection diagnostics miss once
#' marker levels are aligned.
#'
#' The method is a permutation test in the style of the Network Comparison
#' Test (van Borkulo et al., 2023) on Spearman partial correlations (the
#' Gaussian graphical model network implied by the correlation matrix;
#' Williams & Rast, 2020). It reports:
#' \itemize{
#'   \item global structure M, the largest absolute edge difference;
#'   \item global strength S, the difference in summed absolute edges;
#'   \item every edge, with a permutation P and Holm-adjusted P.
#' }
#' Large groups make small edge differences significant, so an edge is called
#' `Meaningful` only when it is significant **and** its difference exceeds the
#' no-shift threshold `delta`. `delta` is the `probs` quantile of M across
#' random splits of the reference group in the same size ratio as the
#' comparison (conservative, because each split is smaller than the real
#' groups). This follows the configural and structural steps of profile
#' similarity (Morin et al., 2016). Permutations pool each group's
#' within-group ranks, so level or scale differences between the groups do not
#' enter the null. The test complements in-group proportion and
#' prediction strength (Kapp & Tibshirani, 2006; Tibshirani & Walther, 2005).
#'
#' @details
#' The default uses Spearman partial correlations: each marker is ranked
#' within its cohort, with average ranks for ties. Complete-data Spearman
#' correlation is the sample Pearson correlation of these ranks. Its inverse
#' gives correlation-implied partial correlations; if inversion fails, a
#' `1e-6` diagonal ridge is added before retrying. This is not a shrinkage or
#' graphical-lasso covariance estimator. Rows incomplete in selected markers
#' are excluded by the public comparison. The internal missing-data fallback
#' uses pairwise-complete correlations.
#'
#' Strictly increasing marker transformations preserve ranks and hence the
#' default test, including mean/SD alignment with positive SD. Transformations
#' that create ties need not preserve results; decreasing transformations can
#' reverse signed edges. Whole-cohort structure can differ solely because
#' phenotype prevalence differs despite unchanged within-phenotype structure;
#' `by = "cluster"` compares within assigned phenotypes to address this.
#'
#' Permutations pool each cohort's ranks divided by its size plus one, then
#' randomly reassign cohort labels with fixed group sizes. Global structure
#' uses an upper tail of the maximum absolute partial-correlation difference;
#' global strength uses a two-sided absolute tail. Each P is `(1 + exceedances)
#' / (n_perm + 1)`. The global tables add `PResolution = 1 / (n_perm + 1)`
#' and `NResamples = n_perm`; Printed output shows their resolution
#' without changing P. Edge P values use the same plus-one construction,
#' with Holm adjustment across all marker pairs within each comparison.
#'
#' @param object A finalized SOM + Mclust model from
#'   [CreateClusterModel_SOM_MClust()], or a data frame (group A).
#' @param data New data (group B): raw data for a model (projected with
#'   [Cluster_Project()] when `by` includes `"cluster"`), or a data frame.
#' @param variables Variables to compare when `object` is a data frame;
#'   defaults to the model's variables.
#' @param by `"overall"`, `"cluster"`, or both. Cluster comparisons pair
#'   training people in cluster k with new people assigned to k (models only).
#' @param n_perm Number of permutations. The smallest possible Holm-adjusted
#'   edge P is (number of edges) / (`n_perm` + 1); a message is shown when
#'   this cannot fall below `alpha`.
#' @param alpha Significance level for Holm-adjusted edges.
#' @param n_splits,probs No-shift splits and the quantile used for `delta`.
#' @param min_n Smallest group size for a within-cluster comparison.
#' @param method Correlation method (default `"spearman"`).
#' @param seed Random seed.
#' @param labels Two group names for plot axes, legends, and facets.
#' @param variable_groups Optional named character vector mapping variables to groups.
#' @param edge_threshold Minimum absolute partial correlation shown in side-by-side networks.
#' @return Object of class `ClusterStructureComparison` with `global`,
#'   `edges`, `by_cluster` (list), `no_shift`, `verdict`, `policy`, and
#'   `plots`: `Heatmap`, `Agreement`, `DifferenceNetwork`,
#'   `SideBySideNetwork`, and `Volcano`. Each available cluster has the same plots.
#' @references
#' van Borkulo CD, et al. (2023). Comparing network structures on three
#' aspects: a permutation test. Psychological Methods 28(6):1273-1285.
#'
#' Williams DR, Rast P (2020). Back to the basics: rethinking partial
#' correlation network methodology. British Journal of Mathematical and
#' Statistical Psychology 73(2):187-212.
#'
#' Morin AJS, et al. (2016). Person-centered methodologies in the
#' organizational sciences: introduction to the feature topic. Organizational
#' Research Methods 19(2):231-254.
#'
#' Kapp AV, Tibshirani R (2006). Are clusters found in one dataset present in
#' another dataset? Biostatistics 8(1):9-31.
#'
#' Tibshirani R, Walther G (2005). Cluster validation by prediction strength.
#' Journal of Computational and Graphical Statistics 14(3):511-528.
#' @export
#' @seealso [Cluster_CompareModels()],
#'   [Cluster_ModelSelectionTable()]
Cluster_CompareStructure <- function(object, data, variables = NULL,
                                    by = c("overall", "cluster"), n_perm = 5000L,
                                    alpha = 0.05, n_splits = 200L, probs = 0.95,
                                    min_n = 30L, method = "spearman", seed = 23492L,
                                    labels = c("Reference", "Comparison"),
                                    variable_groups = NULL, edge_threshold = 0.1) {
  .StructureValidatePlotOptions(labels, variable_groups, edge_threshold)
  by <- match.arg(by, several.ok = TRUE)
  is_model <- inherits(object, "Pipeline_SOM_MClust")
  if (is_model) {
    variables <- variables %||% object$vars_used
    ref <- .StructureTrainingData(object)
    if (is.null(ref)) return(.StructureTrainingUnavailable())
    vars_Input <- variables
    if (identical(object$Specification$preprocessing$ZScoreType, "PreZScored"))
      vars_Input <- object$ZScoreVars[match(variables, object$vars_used)]
    A <- ref$X[, variables, drop = FALSE]
    cl_a <- ref$cluster
    if ("cluster" %in% by) {
      proj <- Cluster_Project(object, data, seed = seed)
      B <- as.matrix(proj$DataWithClusters[, vars_Input, drop = FALSE])
      cl_b <- proj$DataWithClusters$Cluster
    } else {
      B <- as.matrix(data[, vars_Input, drop = FALSE]); cl_b <- NULL
    }
    colnames(B) <- variables
  } else {
    if (!is.data.frame(object) || !is.data.frame(data)) {
      stop("`object` must be a finalized Pipeline_SOM_MClust model or a data frame.", call. = FALSE)
    }
    variables <- variables %||% intersect(names(object), names(data))
    variables <- variables[vapply(object[variables], is.numeric, logical(1))]
    if (length(variables) < 2L) stop("Need at least two numeric variables.", call. = FALSE)
    A <- as.matrix(object[, variables, drop = FALSE]); B <- as.matrix(data[, variables, drop = FALSE])
    cl_a <- cl_b <- NULL
    if ("cluster" %in% by) {
      message("Cluster comparisons need a model; comparing overall structure only.")
      by <- "overall"
    }
  }
  keep_a <- stats::complete.cases(A); keep_b <- stats::complete.cases(B)
  out <- .StructureRun(A[keep_a, , drop = FALSE], B[keep_b, , drop = FALSE],
    if (is.null(cl_a)) NULL else cl_a[keep_a], if (is.null(cl_b)) NULL else cl_b[keep_b],
    by = by, n_perm = n_perm, alpha = alpha, n_splits = n_splits, probs = probs,
    min_n = min_n, method = method, seed = seed)
  out$variables <- variables
  out$variable_labels <- if (is_model) object$Specification$variable_labels[variables] else
    stats::setNames(vapply(variables, function(v) .ClusterVariableLabel(object, v), character(1)), variables)
  .StructureAttachPlots(out, labels, variable_groups, edge_threshold)
}

#' Shared engine for Cluster_CompareStructure() and Cluster_Project()
#' @noRd
.StructureRun <- function(A, B, cl_a = NULL, cl_b = NULL, by = "overall", n_perm = 2000L,
                          alpha = 0.05, n_splits = 200L, probs = 0.95, min_n = 30L,
                          method = "spearman", seed = 23492L, no_shift = NULL) {
  no_shift <- no_shift %||% .StructureNoShift(A, nrow(A), nrow(B), n_splits, probs, method, seed)
  overall <- .StructureCompare(A, B, n_perm, no_shift$delta, alpha, method, seed + 1L)
  by_cluster <- NULL
  if ("cluster" %in% by && !is.null(cl_a) && !is.null(cl_b)) {
    levels_k <- sort(intersect(unique(stats::na.omit(cl_a)), unique(stats::na.omit(cl_b))))
    by_cluster <- lapply(levels_k, function(k) {
      Ak <- A[cl_a %in% k, , drop = FALSE]; Bk <- B[cl_b %in% k, , drop = FALSE]
      if (nrow(Ak) < min_n || nrow(Bk) < min_n) return(NULL)
      ns <- .StructureNoShift(Ak, nrow(Ak), nrow(Bk), n_splits, probs, method, seed + 10L + as.integer(k))
      res <- .StructureCompare(Ak, Bk, n_perm, ns$delta, alpha, method, seed + 100L + as.integer(k))
      res$no_shift <- ns
      res
    })
    names(by_cluster) <- as.character(levels_k)
    by_cluster <- by_cluster[!vapply(by_cluster, is.null, logical(1))]
  }
  M <- overall$global$Statistic[1]
  n_meaningful <- sum(overall$edges$Meaningful, na.rm = TRUE)
  verdict <- sprintf(
    "Structure: M = %.3f (no-shift %s %.3f, P = %s); %d of %d edges differ meaningfully (Holm P < %.2g and |difference| > %.3f)",
    M, paste0(round(100 * no_shift$probs), "th pct"), no_shift$delta,
    .FormatResampledP(overall$global$P[1], overall$global$PResolution[1]),
    n_meaningful, nrow(overall$edges), alpha, no_shift$delta)
  if (isTRUE(overall$holm_floor_blocks)) {
    message(sprintf("With %d permutations the smallest Holm-adjusted edge P is %.3f; increase n_perm.",
                    n_perm, overall$holm_floor))
  }
  structure(list(
    global = overall$global, edges = overall$edges, by_cluster = by_cluster,
    no_shift = no_shift, verdict = verdict,
    policy = list(method = method, network = "correlation-implied partial correlations",
                  n_perm = n_perm, alpha = alpha, adjust = "holm",
                  delta_rule = sprintf("%gth percentile of the largest edge difference across %d size-ratio-matched splits of the reference group",
                                       100 * no_shift$probs, no_shift$n_splits),
                  holm_floor = overall$holm_floor)),
    class = "ClusterStructureComparison")
}

#' Training z-scores and clusters aligned to complete cases
#' @noRd
.StructureTrainingData <- function(object) {
  df <- object$DataWithClusters
  if (is.null(df$Cluster)) return(NULL)
  z <- .SOMTrainingMatrix(object)
  if (is.null(z) || !nrow(z)) return(NULL)
  if (identical(object$Specification$preprocessing$ZScoreType, "PreZScored")) {
    colnames(z) <- object$vars_used
  } else {
    colnames(z) <- sub("^Z_", "", colnames(z))
  }
  # The retained SOM input contains only rows that entered the fit.
  if (nrow(z) != nrow(df)) {
    df <- df[!is.na(df$Cluster), , drop = FALSE]
    if (nrow(z) != nrow(df)) stop("Structure training scores are not aligned to eligible people.", call. = FALSE)
  }
  complete <- stats::complete.cases(z) & !is.na(df$Cluster)
  if (!any(complete)) return(NULL)
  list(X = z[complete, , drop = FALSE], cluster = df$Cluster[complete])
}

.StructureTrainingUnavailable <- function() {
  warning("Structure test skipped because training rows are unavailable.", call. = FALSE)
  NULL
}

#' Structure reference stored at finalize
#' @noRd
.StructureReference <- function(zmat, cluster, control = list()) {
  control <- utils::modifyList(list(enabled = TRUE, method = "spearman", n_splits = 200L,
                                    probs = 0.95, seed = 23492L), control)
  if (!isTRUE(control$enabled)) return(NULL)
  colnames(zmat) <- sub("^Z_", "", colnames(zmat))
  list(
    overall = .StructureNet(zmat, control$method),
    by_cluster = lapply(split(seq_len(nrow(zmat)), cluster),
                        function(i) .StructureNet(zmat[i, , drop = FALSE], control$method)),
    no_shift = .StructureNoShift(zmat, n_splits = control$n_splits, probs = control$probs,
                                 method = control$method, seed = control$seed),
    variables = colnames(zmat), control = control)
}

#' @export
print.ClusterStructureComparison <- function(x, ...) {
  cat("Cluster structure comparison\n", x$verdict, "\n\n", sep = "")
  df_Global <- x$global
  df_Global$P <- .FormatResampledP(df_Global$P, df_Global$PResolution %||% NA_real_)
  print(df_Global)
  top <- x$edges[x$edges$Meaningful %in% TRUE, c("Var1", "Var2", "PcorA", "PcorB", "PcorDiff", "P_Holm")]
  if (nrow(top)) { cat("\nMeaningful edges (largest first):\n"); print(top) }
  if (length(x$by_cluster)) {
    cat("\nWithin cluster:\n")
    print(tibble::tibble(
      Cluster = names(x$by_cluster),
      M = vapply(x$by_cluster, function(r) r$global$Statistic[1], numeric(1)),
      P = vapply(x$by_cluster, function(r) .FormatResampledP(r$global$P[1],
        r$global$PResolution[1] %||% NA_real_), character(1)),
      Meaningful = vapply(x$by_cluster, function(r) sum(r$edges$Meaningful, na.rm = TRUE), integer(1))))
  }
  invisible(x)
}

#' Plot edge differences from a structure comparison
#' @description `r lifecycle::badge("superseded")`
#'
#'   `plot()` is superseded by `x$plots$Heatmap`.
#' @param x A `ClusterStructureComparison`.
#' @param cluster `NULL` for the overall comparison, or a cluster label.
#' @param labels Legacy group labels, used only when rebuilding older objects.
#' @param ... Unused.
#' @return The stored ggplot heatmap.
#' @export
#' @seealso [Cluster_CompareStructure()],
#'   [Cluster_CompareModels()]
plot.ClusterStructureComparison <- function(x, cluster = NULL, labels = c("A", "B"), ...) {
  res <- if (is.null(cluster)) x else x$by_cluster[[as.character(cluster)]]
  if (is.null(res)) stop("No comparison for that cluster.", call. = FALSE)
  if (!is.null(res$plots)) return(res$plots$Heatmap)
  .StructureHeatmap(.StructurePlotContext(x, res, labels = labels,
    title = if (is.null(cluster)) "Marker relationship differences" else paste("Cluster", cluster)))
}
