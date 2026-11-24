# Novelty scoring for SOM projections ---------------------------------------
#
# Three levels, kept separate on purpose:
#   * person: a conformal p-value for "is this person farther from the map than
#     training people are?", with a fixed per-person threshold;
#   * cohort: does the projected cohort sit farther from the map, or on
#     different parts of it, than training did?
#   * group: do unusual people concentrate in Holm-significant map
#     neighbourhoods with enough members?
# Membership probability is deliberately not used here: a low probability means
# "between known clusters", which is a different question from "outside them".

.SOMFitClassLevels <- c("Good fit", "Uncertain membership", "Outlier",
  "Member of candidate new group")
.SOMHardFitClassLevels <- c("Good fit", "Outlier", "Member of candidate new group")

# Conformal p-value of each distance against a reference sample:
# (1 + #reference >= d) / (n + 1). Valid without distributional assumptions
# when the new person is exchangeable with the reference people.
.SOMConformalP <- function(distance, reference) {
  reference <- sort(reference[is.finite(reference)])
  n <- length(reference)
  p <- rep(NA_real_, length(distance))
  ok <- is.finite(distance)
  if (!n) return(p)
  p[ok] <- (1 + n - findInterval(distance[ok], reference, left.open = TRUE)) / (n + 1)
  p
}

# The same p-value for each training person against the other training people.
.SOMTrainingConformalP <- function(distance) {
  ok <- is.finite(distance)
  reference <- sort(distance[ok])
  n <- length(reference)
  p <- rep(NA_real_, length(distance))
  if (n < 2L) return(p)
  p[ok] <- (n - findInterval(distance[ok], reference, left.open = TRUE)) / n
  p
}

# Person-level novelty columns from conformal p-values.
.SOMNoveltyColumns <- function(p, novelty_alpha, group_screen_alpha) {
  q <- rep(NA_real_, length(p))
  ok <- !is.na(p)
  q[ok] <- stats::p.adjust(p[ok], method = "BH")
  list(NoveltyP = p, NoveltyQ = q,
    Flag_Outlier = ifelse(ok, p <= novelty_alpha, NA),
    Flag_Unusual = ifelse(ok, p <= group_screen_alpha, NA))
}

# Attainable chance rate of p <= alpha for a reference of size n.
.SOMChanceRate <- function(alpha, n) {
  if (!is.finite(n) || n < 1) return(alpha)
  floor(alpha * (n + 1)) / (n + 1)
}

.SOMFitClass <- function(has_distance, outlier, group_member = FALSE, clear = NULL) {
  n <- length(has_distance)
  outlier <- rep_len(if (is.null(outlier)) FALSE else outlier, n) %in% TRUE
  group_member <- rep_len(if (is.null(group_member)) FALSE else group_member, n) %in% TRUE
  if (is.null(clear)) {
    out <- ifelse(group_member, "Member of candidate new group",
      ifelse(outlier, "Outlier", "Good fit"))
    levels <- .SOMHardFitClassLevels
  } else {
    out <- ifelse(group_member, "Member of candidate new group",
      ifelse(outlier, "Outlier", ifelse(!is.na(clear) & clear, "Good fit", "Uncertain membership")))
    levels <- .SOMFitClassLevels
  }
  out[!has_distance] <- NA_character_
  factor(out, levels = levels)
}

.SOMMeanPairwiseDistance <- function(x) {
  if (nrow(x) < 2L) return(NA_real_)
  mean(stats::dist(x))
}

#' Evaluate with a local random stream
#' @param seed Local integer seed.
#' @param expr Expression to evaluate.
#' @return The expression's value, restoring the caller's RNG state even when
#'   the expression fails or creates a previously absent random seed.
#' @noRd
.WithClusterSeed <- function(seed, expr) {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  } else {
    on.exit(if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv()), add = TRUE)
  }
  set.seed(seed)
  expr
}

# Two-sample contingency test: both cohorts' counts are estimates. Remove
# jointly empty categories before Monte Carlo sampling with fixed margins.
.SOMOccupancyTest <- function(training_counts, projected_counts, B = 2000L, seed = 1L) {
  keep <- training_counts + projected_counts > 0
  counts <- rbind(training_counts[keep], projected_counts[keep])
  if (!ncol(counts) || any(rowSums(counts) == 0)) {
    return(list(statistic = NA_real_, p = NA_real_))
  }
  if (ncol(counts) == 1L) return(list(statistic = 0, p = 1))
  test <- .WithClusterSeed(seed, suppressWarnings(stats::chisq.test(counts,
    simulate.p.value = TRUE, B = B)))
  list(statistic = unname(test$statistic), p = unname(test$p.value))
}

#' Cohort-level shift against the selected training reference
#' @param training_distance Selected finite-reference training distances.
#' @param projected_distance Distances of projected people to the frozen map.
#' @param projected_p Projected novelty p-values.
#' @param group_screen_alpha Unusual-profile screening threshold.
#' @param training_nodes Training best-matching node indices.
#' @param projected_nodes Projected best-matching node indices.
#' @param n_nodes Number of map nodes.
#' @param training_clusters Reported numbered training clusters.
#' @param projected_clusters Reported numbered projected clusters.
#' @param seed RNG-preserving Monte Carlo seed.
#' @param benchmark Optional cross-fitted fold-versus-remainder effect table.
#' @return A tibble retaining test statistics and p-values, with `EffectSize`,
#'   `EffectName`, and descriptive fold-effect bounds `NoShiftLow`/`NoShiftHigh`.
#' @noRd
.SOMCohortShift <- function(training_distance, projected_distance, projected_p,
    group_screen_alpha, training_nodes, projected_nodes, n_nodes,
    training_clusters, projected_clusters, seed = 1L, benchmark = NULL) {
  training_distance <- training_distance[is.finite(training_distance)]
  projected_distance <- projected_distance[is.finite(projected_distance)]
  projected_p <- projected_p[!is.na(projected_p)]
  n_train <- length(training_distance)
  n_proj <- length(projected_distance)
  rank_test <- if (n_train && n_proj) suppressWarnings(stats::wilcox.test(projected_distance,
    training_distance, alternative = "greater", exact = FALSE)) else NULL
  ks <- if (n_train && n_proj) suppressWarnings(stats::ks.test(projected_distance, training_distance)) else NULL
  chance <- .SOMChanceRate(group_screen_alpha, n_train)
  unusual <- sum(projected_p <= group_screen_alpha)
  excess_p <- if (length(projected_p)) stats::pbinom(unusual - 1L, length(projected_p), chance,
    lower.tail = FALSE) else NA_real_
  occupancy <- .SOMOccupancyTest(tabulate(training_nodes, n_nodes),
    tabulate(projected_nodes, n_nodes), seed = seed)
  cluster_levels <- sort(unique(stats::na.omit(c(training_clusters, projected_clusters))))
  prevalence <- .SOMOccupancyTest(
    tabulate(match(training_clusters, cluster_levels), length(cluster_levels)),
    tabulate(match(projected_clusters, cluster_levels), length(cluster_levels)), seed = seed)
  distance_effect <- if (is.null(rank_test)) NA_real_ else unname(rank_test$statistic) / (n_train * n_proj)
  distribution_effect <- if (is.null(ks)) NA_real_ else unname(ks$statistic)
  node_divergence <- .NodeOccupancyJSD(tabulate(training_nodes, n_nodes),
    tabulate(projected_nodes, n_nodes))
  cluster_divergence <- .NodeOccupancyJSD(
    tabulate(match(training_clusters, cluster_levels), length(cluster_levels)),
    tabulate(match(projected_clusters, cluster_levels), length(cluster_levels)))
  low <- high <- rep(NA_real_, 5L)
  if (!is.null(benchmark) && nrow(benchmark)) {
    low[1:2] <- vapply(benchmark[c("DistanceShift", "DistanceDistribution")], min, numeric(1))
    high[1:2] <- vapply(benchmark[c("DistanceShift", "DistanceDistribution")], max, numeric(1))
  }
  dplyr::tibble(
    EffectSize = c(distance_effect, distribution_effect,
      if (length(projected_p)) unusual / length(projected_p) - chance else NA_real_,
      node_divergence, cluster_divergence),
    EffectName = c("P(projected > training)", "Kolmogorov-Smirnov D",
      "Excess unusual share", "Jensen-Shannon divergence", "Jensen-Shannon divergence"),
    NoShiftLow = low, NoShiftHigh = high,
    Test = c("Distance shift", "Distance distribution", "Unusual-profile excess",
      "Node occupancy", "Cluster prevalence"),
    Question = c(
      "Are projected people farther from the map than training people?",
      "Does the distance distribution differ in shape or location?",
      paste0("Are more people unusual (p <= ", group_screen_alpha, ") than expected by chance?"),
      "Do projected people land on the map in the training proportions?",
      "Are clusters as common as in training? (approximate inference)"),
    Statistic = c(
      if (is.null(rank_test)) NA_real_ else unname(rank_test$statistic) / (n_train * n_proj),
      if (is.null(ks)) NA_real_ else unname(ks$statistic),
      if (length(projected_p)) unusual / length(projected_p) else NA_real_,
      occupancy$statistic, prevalence$statistic),
    StatisticName = c("P(projected > training)", "Kolmogorov-Smirnov D",
      "Observed share", "Chi-square", "Chi-square"),
    Expected = c(0.5, 0, chance, NA_real_, NA_real_),
    P = c(if (is.null(rank_test)) NA_real_ else rank_test$p.value,
      if (is.null(ks)) NA_real_ else ks$p.value, excess_p, occupancy$p, prevalence$p))
}

# Group level: Holm-significant neighbourhoods merged by centre adjacency;
# spread is descriptive and does not veto candidate groups.
.SOMNoveltyGroups <- function(df_Individual, zmat, complete_rows, object, min_n,
    df_Training, chance_rate) {
  if (length(min_n) != 1L || !is.finite(min_n) || min_n < 1 || min_n != as.integer(min_n)) {
    stop("novel_group_min_n must be a positive integer.")
  }
  nodes <- df_Individual$SOM_Node[complete_rows]
  unusual <- df_Individual$Flag_Unusual[complete_rows] %in% TRUE
  codes <- object$ModelInfo_SOM$som_codes
  adjacent <- .SOMGridAdjacency(object$ModelInfo_SOM$som_model$grid$pts)
  neighbourhoods <- lapply(seq_len(nrow(codes)), function(i) which(adjacent[i, ]))
  training_unusual <- df_Training$Flag_Unusual
  tests <- dplyr::bind_rows(lapply(seq_along(neighbourhoods), function(i) {
    inside <- nodes %in% neighbourhoods[[i]]
    observed <- sum(inside & unusual)
    training_inside <- df_Training$SOM_Node %in% neighbourhoods[[i]] & !is.na(training_unusual)
    training_n <- sum(training_inside)
    training_hits <- sum(training_unusual[training_inside])
    # Shrink toward the chance rate with ten pseudo-people, so a neighbourhood
    # with no unusual training people does not get an expected rate of zero.
    probability <- (training_hits + 10 * chance_rate) / (training_n + 10)
    tibble::tibble(NodeID = i, ProjectedN = sum(inside), TrainingN = training_n,
      TrainingUnusualN = training_hits, TrainingUnusualRate = probability,
      UnusualN = observed, ExpectedN = probability * sum(inside),
      P = if (observed > 0) stats::pbinom(observed - 1L, sum(inside), probability, lower.tail = FALSE) else 1)
  }))
  tests$HolmP <- stats::p.adjust(tests$P, "holm")
  merged <- .SOMMergeNeighbourhoods(which(tests$HolmP < .05), neighbourhoods, adjacent)
  node_clusters <- object$ProbFit$node$Cluster
  cluster_profiles <- object$ModelInfo_SOM$ProjectionReference$cluster_profiles
  if (is.null(cluster_profiles) || !length(cluster_profiles)) {
    counts <- tabulate(df_Training$SOM_Node, nrow(codes))
    cluster_profiles <- lapply(split(seq_len(nrow(codes)), node_clusters), function(idx) {
      if (sum(counts[idx]) == 0) return(colMeans(codes[idx, , drop = FALSE]))
      colSums(codes[idx, , drop = FALSE] * counts[idx]) / sum(counts[idx])
    })
  }
  groups <- dplyr::bind_rows(lapply(seq_along(merged), function(i) {
    selected <- unusual & nodes %in% merged[[i]]
    member_z <- zmat[selected, , drop = FALSE]
    profile <- colMeans(member_z)
    distances <- vapply(cluster_profiles, function(x) sum((x - profile)^2), numeric(1))
    nearest <- if (any(is.finite(distances))) {
      which.min(replace(distances, !is.finite(distances), Inf))
    } else NA_integer_
    reference_profile <- if (!is.na(nearest)) cluster_profiles[[nearest]] else
      stats::setNames(rep(NA_real_, length(profile)), names(profile))
    candidate <- sum(selected) >= min_n
    tibble::tibble(Group = i, Nodes = list(merged[[i]]), N = sum(selected),
      Members = list(df_Individual$.row_id[complete_rows][selected]),
      ShareOfUnusual = sum(selected) / sum(unusual),
      Clusters = list(sort(unique(node_clusters[merged[[i]]]))),
      NearestCluster = if (is.na(nearest)) NA_integer_ else as.integer(names(cluster_profiles)[nearest]),
      Spread = .SOMMeanPairwiseDistance(member_z),
      MeanZ = list(profile), TrainingClusterMeanZ = list(reference_profile),
      DifferenceZ = list(profile - reference_profile), Candidate = candidate,
      Label = paste0(if (candidate) "candidate new phenotype" else "unusual-profile cluster on the map",
        " (n=", sum(selected), ")"))
  }))
  if (!length(merged)) groups <- tibble::tibble(Group = integer(), Nodes = list(), N = integer(),
    Members = list(), ShareOfUnusual = numeric(), Clusters = list(), NearestCluster = integer(),
    Spread = numeric(),
    MeanZ = list(), TrainingClusterMeanZ = list(), DifferenceZ = list(),
    Candidate = logical(), Label = character())
  candidate <- nrow(groups) > 0 && any(groups$Candidate)
  excess_p <- if (length(unusual)) stats::pbinom(sum(unusual) - 1L, length(unusual), chance_rate,
    lower.tail = FALSE) else NA_real_
  overall <- tibble::tibble(N = length(unusual), UnusualN = sum(unusual),
    ExpectedN = length(unusual) * chance_rate, P = excess_p, Excess = !is.na(excess_p) & excess_p < .05)
  list(groups = groups, neighbourhood_tests = tests, overall_excess = overall,
    verdict = paste(if (candidate) paste(groups$Label[groups$Candidate], collapse = ", ")
      else "no candidate new phenotype",
      if (overall$Excess) "more unusual profiles than expected by chance"
      else "no excess of unusual profiles", sep = "; "))
}

#' Cross-fitted SOM distance calibration
#' @param zmat Complete standardized training matrix, using frozen preprocessing.
#' @param grid Resolved SOM grid.
#' @param epochs Number of batch training epochs.
#' @param folds Number of balanced held-out folds.
#' @param seed Independent calibration seed; the caller's RNG state is restored.
#' @param variables Original variable names for residual columns.
#' @param row_ids Original row identifiers for complete people.
#' @return A list with `fold` membership, Euclidean `distance`, and
#'   `residuals` as returned by `.SOMResiduals()` in original complete-row order.
#' @noRd
.SOMCrossFit <- function(zmat, grid, epochs, folds, seed, variables, row_ids) {
  if (!is.numeric(folds) || length(folds) != 1L || !is.finite(folds) ||
      folds != as.integer(folds) || folds < 2L || folds > nrow(zmat)) {
    stop("crossfit_folds must be an integer from 2 through the number of complete training people.", call. = FALSE)
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != as.integer(seed)) {
    stop("seed_crossfit must be a single nonnegative integer seed.", call. = FALSE)
  }
  .WithClusterSeed(seed, {
    fold <- sample(rep(seq_len(folds), length.out = nrow(zmat)))
    residual <- matrix(NA_real_, nrow(zmat), ncol(zmat))
    for (i in seq_len(folds)) {
      held_out <- fold == i
      training <- zmat[!held_out, , drop = FALSE]
      init <- training[sample.int(nrow(training), nrow(grid$pts),
        replace = nrow(training) < nrow(grid$pts)), , drop = FALSE]
      model <- kohonen::supersom(list(training), grid = grid, init = list(init),
        mode = "batch", rlen = epochs, keep.data = FALSE, cores = 1L)
      codes <- as.matrix(model$codes[[1]])
      mapped <- kohonen::map(model, newdata = zmat[held_out, , drop = FALSE])
      residual[held_out, ] <- zmat[held_out, , drop = FALSE] - codes[mapped$unit.classif, , drop = FALSE]
    }
    # Reuse the residual representation and variable-summary machinery.
    residuals <- .SOMResiduals(residual, matrix(0, 1L, ncol(zmat)),
      rep(1L, nrow(zmat)), variables, row_ids)
    list(fold = fold, distance = sqrt(rowSums(residual^2)), residuals = residuals)
  })
}

#' Summaries of the selected training distance reference
#' @param individual Row-aligned training table with a selected `SOM_Distance`.
#' @return A list with finite `distance`, overall `mean`, `sd`, `summary`
#'   quantiles, and `by_cluster` mean, standard deviation and p90/p95/p99.
#' @noRd
.SOMDistanceSummary <- function(individual) {
  distance <- individual$SOM_Distance[is.finite(individual$SOM_Distance)]
  summary <- stats::quantile(distance, c(0, .25, .5, .75, .95, 1), na.rm = TRUE)
  names(summary) <- c("min", "q25", "median", "q75", "p95", "max")
  by_cluster <- individual %>%
    dplyr::filter(is.finite(.data$SOM_Distance), !is.na(.data$Cluster)) %>%
    dplyr::group_by(.data$Cluster) %>%
    dplyr::summarise(n = dplyr::n(), mean = mean(.data$SOM_Distance),
      sd = stats::sd(.data$SOM_Distance),
      p90 = stats::quantile(.data$SOM_Distance, .90),
      p95 = stats::quantile(.data$SOM_Distance, .95),
      p99 = stats::quantile(.data$SOM_Distance, .99), .groups = "drop")
  list(distance = distance, mean = mean(distance), sd = stats::sd(distance),
    summary = summary, by_cluster = by_cluster)
}

#' Merge significant neighbourhoods by adjacent centre nodes
#' @param centres Significant neighbourhood centre node indices.
#' @param neighbourhoods Node-index lists, indexed by centre node.
#' @param adjacent Logical centre-node adjacency matrix.
#' @return A list of sorted neighbourhood-node unions, one per connected
#'   component of significant centres. Shared outer nodes alone never merge groups.
#' @noRd
.SOMMergeNeighbourhoods <- function(centres, neighbourhoods, adjacent) {
  merged <- list()
  remaining <- sort(unique(centres))
  while (length(remaining)) {
    component <- remaining[1L]
    remaining <- remaining[-1L]
    repeat {
      touching <- if (length(remaining)) {
        colSums(adjacent[component, remaining, drop = FALSE]) > 0L
      } else logical()
      if (!any(touching)) break
      component <- c(component, remaining[touching])
      remaining <- remaining[!touching]
    }
    merged[[length(merged) + 1L]] <- sort(unique(unlist(neighbourhoods[component])))
  }
  merged
}

#' Descriptive no-shift effects across held-out SOM folds
#' @param distance Cross-fitted Euclidean distances in complete-row order.
#' @param fold Cross-fitting fold identifier for each distance.
#' @return A tibble with `Fold`, held-out `N`, remaining `ReferenceN`,
#'   `DistanceShift` (probability of superiority, half weight for ties) and
#'   `DistanceDistribution` (KS D). Folds are dependent; these are descriptive
#'   benchmarks, not independent experiments or confidence intervals.
#' @noRd
.SOMCrossFitBenchmark <- function(distance, fold) {
  dplyr::bind_rows(lapply(sort(unique(fold)), function(i) {
    held_out <- distance[fold == i]
    reference <- distance[fold != i]
    rank <- suppressWarnings(stats::wilcox.test(held_out, reference,
      alternative = "greater", exact = FALSE))
    ks <- suppressWarnings(stats::ks.test(held_out, reference))
    tibble::tibble(Fold = i, N = length(held_out), ReferenceN = length(reference),
      DistanceShift = unname(rank$statistic) / (length(held_out) * length(reference)),
      DistanceDistribution = unname(ks$statistic))
  }))
}

#' Reject retired SOM novelty thresholds consistently at fit and projection
#' @param arguments Names of explicitly supplied retired arguments.
#' @return NULL for no retired arguments; otherwise errors with migration guidance.
#' @noRd
.SOMRetiredThresholds <- function(arguments) {
  if (length(arguments)) {
    stop(paste(arguments, collapse = ", "), " was removed: novelty is now a conformal p-value with ",
      "a per-person threshold. Use novelty_alpha (and clear_membership_threshold for membership).",
      call. = FALSE)
  }
  invisible(NULL)
}
