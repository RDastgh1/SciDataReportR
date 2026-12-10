# Novelty scoring for SOM projections ---------------------------------------
#
# Three levels, kept separate on purpose:
#   * person: a cross-fitted empirical novelty p-value (conformal-style) for
#     "is this person farther from the map than
#     training people are?", with a fixed per-person threshold;
#   * cohort: does the projected cohort sit farther from the map, or on
#     different parts of it, than training did?
#   * group: do unusual people concentrate in Holm-significant map
#     neighbourhoods with enough members?
# Membership probability is deliberately not used here: a low probability means
# "between known clusters", which is a different question from "outside them".

.SOMFitClassLevels <- c("Good fit", "Uncertain membership", "Unusual profile", "Outlier",
  "Member of candidate new group", "Not mapped (incomplete data)")

#' Validate and factor the shared public fit classification
#' @param values Person-level canonical FitClass labels.
#' @return Factor using all six shared levels; errors on NA or unknown labels.
#' @noRd
.ClusterFitClass <- function(values) {
  values <- as.character(values)
  invalid <- is.na(values) | !values %in% .SOMFitClassLevels
  if (any(invalid)) {
    labels <- unique(ifelse(is.na(values[invalid]), "<NA>", values[invalid]))
    stop("Internal FitClass error: NA or unknown value(s): ",
      paste(labels, collapse = ", "), call. = FALSE)
  }
  factor(values, levels = .SOMFitClassLevels)
}

# Cross-fitted empirical novelty p-value (conformal-style) against a reference:
# (1 + #reference >= d) / (n + 1). Cross-fitted empirical novelty p-value
# (conformal-style): reference people use maps fitted without them; projected
# people use the final full-data map. Calibration is empirical, and
# split-conformal finite-sample validity is not guaranteed. Inclusive ties are
# conservative; the projection resolution is 1 / (n + 1).
.SOMConformalP <- function(distance, reference) {
  reference <- sort(reference[is.finite(reference)])
  n <- length(reference)
  p <- rep(NA_real_, length(distance))
  ok <- is.finite(distance)
  if (!n) return(p)
  p[ok] <- (1 + n - findInterval(distance[ok], reference, left.open = TRUE)) / (n + 1)
  p
}

# Cross-fitted empirical novelty p-value (conformal-style) for each training
# person against the other training people; training resolution is 1 / n.
.SOMTrainingConformalP <- function(distance) {
  ok <- is.finite(distance)
  reference <- sort(distance[ok])
  n <- length(reference)
  p <- rep(NA_real_, length(distance))
  if (n < 2L) return(p)
  p[ok] <- (n - findInterval(distance[ok], reference, left.open = TRUE)) / n
  p
}

#' Person-level novelty flags and informational multiplicity adjustment
#' @param p Empirical person-level p-values.
#' @param outlier_alpha Resolved outlier cutoff, including finite-reference fallback.
#' @param group_screen_alpha Independent new-group screening cutoff.
#' @return List with NoveltyP, informational BH-adjusted NoveltyQ, Flag_Outlier
#'   and the new-group screen Flag_Unusual; unavailable p-values retain NA.
#' @noRd
.SOMNoveltyColumns <- function(p, outlier_alpha, group_screen_alpha) {
  q <- rep(NA_real_, length(p))
  ok <- !is.na(p)
  q[ok] <- stats::p.adjust(p[ok], method = "BH")
  list(NoveltyP = p, NoveltyQ = q,
    Flag_Outlier = ifelse(ok, p <= outlier_alpha, NA),
    Flag_Unusual = ifelse(ok, p <= group_screen_alpha, NA))
}

# Attainable chance rate of p <= alpha for a reference of size n.
.SOMChanceRate <- function(alpha, n) {
  if (!is.finite(n) || n < 1) return(alpha)
  floor(alpha * (n + 1)) / (n + 1)
}

#' Beta-binomial predictive upper tail without an added dependency
#' @param observed Integer lower endpoint, included in the upper tail.
#' @param size Nonnegative integer number of projected people.
#' @param a,b Nonnegative beta shapes; one zero shape denotes its point-mass limit.
#' @param log_p Return the log probability, retaining tails below machine range.
#' @return A scalar probability of X >= observed, or its logarithm. A zero
#'   first shape gives probability zero for any positive observed count.
#' @noRd
.SOMBetaBinomialTail <- function(observed, size, a, b, log_p = FALSE) {
  if (length(observed) != 1L || length(size) != 1L ||
      !is.finite(observed) || !is.finite(size) || size < 0 ||
      observed != floor(observed) || size != floor(size) ||
      length(a) != 1L || length(b) != 1L || !is.finite(a) ||
      !is.finite(b) || a < 0 || b < 0 || a + b <= 0) {
    stop("Beta-binomial counts must be integers and shapes nonnegative with a positive sum.")
  }
  log_tail <- if (observed <= 0) 0 else if (observed > size || a == 0) -Inf else if (b == 0) 0 else {
    # Rising-factorial sums avoid subtracting nearly equal log-beta values
    # when training counts are large. Sum the upper tail directly, never 1-CDF.
    offsets <- seq_len(size) - 1
    log_a <- c(0, cumsum(log(a + offsets)))
    log_b <- c(0, cumsum(log(b + offsets)))
    x <- seq.int(observed, size)
    log_mass <- lchoose(size, x) + log_a[x + 1] + log_b[size - x + 1] -
      sum(log(a + b + offsets))
    largest <- max(log_mass)
    min(0, largest + log(sum(exp(log_mass - largest))))
  }
  if (log_p) log_tail else exp(log_tail)
}

#' Exclusive novelty and boundary classification
#' @param has_distance Indicator of a mapped person.
#' @param outlier Person-level outlier flag.
#' @param group_member Recurring candidate-group membership flag.
#' @param unusual Distance-fit unusual flag, overridden by outlier or group membership.
#' @param boundary Saved soft boundary flag, or NULL for probability-free models.
#' @return FitClass factor with candidate, outlier, unusual then boundary precedence;
#'   all workflows retain the six shared levels. Probability-free workflows
#'   do not assign Uncertain membership; unmapped people have an explicit label.
#' @noRd
.SOMFitClass <- function(has_distance, outlier, group_member = FALSE, boundary = NULL, unusual = FALSE) {
  n <- length(has_distance)
  outlier <- rep_len(if (is.null(outlier)) FALSE else outlier, n) %in% TRUE
  group_member <- rep_len(if (is.null(group_member)) FALSE else group_member, n) %in% TRUE
  if (is.null(boundary)) {
    out <- ifelse(group_member, "Member of candidate new group",
      ifelse(outlier, "Outlier", "Good fit"))
  } else {
    out <- ifelse(group_member, "Member of candidate new group",
      ifelse(outlier, "Outlier", ifelse(boundary %in% TRUE, "Uncertain membership", "Good fit")))
  }
  unusual <- rep_len(unusual, n) %in% TRUE
  out[unusual & !outlier & !group_member] <- "Unusual profile"
  out[!has_distance] <- "Not mapped (incomplete data)"
  .ClusterFitClass(out)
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
.SOMOccupancyTest <- function(training_counts, projected_counts, B = 2000L, seed = 23492L) {
  keep <- training_counts + projected_counts > 0
  counts <- rbind(training_counts[keep], projected_counts[keep])
  if (!ncol(counts) || any(rowSums(counts) == 0)) {
    return(list(statistic = NA_real_, p = NA_real_, resamples = NA_integer_))
  }
  if (ncol(counts) == 1L) return(list(statistic = 0, p = 1, resamples = NA_integer_))
  test <- .WithClusterSeed(seed, suppressWarnings(stats::chisq.test(counts,
    simulate.p.value = TRUE, B = B)))
  list(statistic = unname(test$statistic), p = unname(test$p.value), resamples = as.integer(B))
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
#' @param benchmark Optional size-matched effect ranges with NoShiftLow,
#'   NoShiftHigh and NoShiftMedian in effect row order.
#' @return A tibble retaining test statistics and p-values, with `EffectSize`,
#'   `EffectName`, NoShiftMedian, and size-matched NoShiftLow/NoShiftHigh bounds.
#' @noRd
.SOMCohortShift <- function(training_distance, projected_distance, projected_p,
    group_screen_alpha, training_nodes, projected_nodes, n_nodes,
    training_clusters, projected_clusters, seed = 23492L, benchmark = NULL) {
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
  rank_k <- floor(group_screen_alpha * (n_train + 1))
  excess_p <- if (length(projected_p)) .SOMBetaBinomialTail(unusual,
    length(projected_p), rank_k, n_train + 1 - rank_k) else NA_real_
  occupancy <- .SOMOccupancyTest(tabulate(training_nodes, n_nodes),
    tabulate(projected_nodes, n_nodes), seed = seed)
  cluster_levels <- sort(unique(stats::na.omit(c(training_clusters, projected_clusters))))
  prevalence <- .SOMOccupancyTest(
    tabulate(match(training_clusters, cluster_levels), length(cluster_levels)),
    tabulate(match(projected_clusters, cluster_levels), length(cluster_levels)), seed = seed)
  distance_effect <- if (is.null(rank_test)) NA_real_ else unname(rank_test$statistic) / (as.double(n_train) * n_proj)
  distribution_effect <- if (is.null(ks)) NA_real_ else unname(ks$statistic)
  node_divergence <- .NodeOccupancyJSD(tabulate(training_nodes, n_nodes),
    tabulate(projected_nodes, n_nodes))
  cluster_divergence <- .NodeOccupancyJSD(
    tabulate(match(training_clusters, cluster_levels), length(cluster_levels)),
    tabulate(match(projected_clusters, cluster_levels), length(cluster_levels)))
  low <- high <- rep(NA_real_, 5L)
  if (!is.null(benchmark) && nrow(benchmark)) {
    low <- benchmark$NoShiftLow
    high <- benchmark$NoShiftHigh
  }
  dplyr::tibble(
    EffectSize = c(distance_effect, distribution_effect,
      if (length(projected_p)) unusual / length(projected_p) - chance else NA_real_,
      node_divergence, cluster_divergence),
    EffectName = c("P(projected > training)", "Kolmogorov-Smirnov D",
      "Excess share below group-screen alpha", "Node occupancy (Jensen-Shannon divergence)",
      "Cluster prevalence (Jensen-Shannon divergence)"),
    NoShiftLow = low, NoShiftHigh = high,
    NoShiftMedian = if (is.null(benchmark)) rep(NA_real_, 5L) else benchmark$NoShiftMedian,
    Test = c("Distance shift", "Distance distribution", "Excess share below group-screen alpha",
      "Node occupancy", "Cluster prevalence"),
    Question = c(
      "Are projected people farther from the map than training people?",
      "Does the distance distribution differ in shape or location?",
      paste0("Are more people below the group-screen alpha (p <= ", group_screen_alpha, ") than expected by chance?"),
      "Do projected people land on the map in the training proportions?",
      paste0("How different are reported cluster proportions? No valid P value; report effect and range descriptively ",
        "(range excludes map and mixture training uncertainty and is too narrow).")),
    Statistic = c(
      if (is.null(rank_test)) NA_real_ else unname(rank_test$statistic) / (as.double(n_train) * n_proj),
      if (is.null(ks)) NA_real_ else unname(ks$statistic),
      if (length(projected_p)) unusual / length(projected_p) else NA_real_,
      occupancy$statistic, prevalence$statistic),
    StatisticName = c("P(projected > training)", "Kolmogorov-Smirnov D",
      "Observed share", "Chi-square", "Chi-square"),
    Expected = c(0.5, 0, chance, NA_real_, NA_real_),
    P = c(if (is.null(rank_test)) NA_real_ else rank_test$p.value,
      if (is.null(ks)) NA_real_ else ks$p.value, excess_p, occupancy$p, NA_real_),
    PResolution = c(NA_real_, NA_real_, NA_real_,
      if (is.na(occupancy$resamples)) NA_real_ else 1 / (occupancy$resamples + 1), NA_real_),
    NResamples = c(NA_integer_, NA_integer_, NA_integer_, occupancy$resamples, NA_integer_))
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
    if (isTRUE(df_Training[["summary"]])) {
      training_n <- sum(df_Training$node_counts[neighbourhoods[[i]]])
      training_hits <- sum(df_Training$node_hits[neighbourhoods[[i]]])
    } else {
      training_inside <- df_Training$SOM_Node %in% neighbourhoods[[i]] & !is.na(training_unusual)
      training_n <- sum(training_inside)
      training_hits <- sum(training_unusual[training_inside])
    }
    # Shrink toward the chance rate with ten pseudo-people, so a neighbourhood
    # with no unusual training people does not get an expected rate of zero.
    probability <- (training_hits + 10 * chance_rate) / (training_n + 10)
    tibble::tibble(NodeID = i, ProjectedN = sum(inside), TrainingN = training_n,
      TrainingUnusualN = training_hits, TrainingUnusualRate = probability,
      UnusualN = observed, ExpectedN = probability * sum(inside),
      P = .SOMBetaBinomialTail(observed, sum(inside),
        training_hits + 10 * chance_rate, training_n - training_hits + 10 * (1 - chance_rate)))
  }))
  tests$HolmP <- stats::p.adjust(tests$P, "holm")
  components <- .SOMMergeNeighbourhoods(which(tests$HolmP < .05), neighbourhoods,
    adjacent, return_centres = TRUE)
  merged <- lapply(components, function(x) sort(unique(unlist(neighbourhoods[x]))))
  owner <- .SOMGroupOwnership(components, neighbourhoods, tests$HolmP, nrow(codes))
  node_clusters <- object$ModelFit$node$Cluster
  cluster_profiles <- object$ModelInfo_SOM$ProjectionReference$cluster_profiles
  if (is.null(cluster_profiles) || !length(cluster_profiles)) {
    counts <- tabulate(df_Training$SOM_Node, nrow(codes))
    cluster_profiles <- lapply(split(seq_len(nrow(codes)), node_clusters), function(idx) {
      if (sum(counts[idx]) == 0) return(colMeans(codes[idx, , drop = FALSE]))
      colSums(codes[idx, , drop = FALSE] * counts[idx]) / sum(counts[idx])
    })
  }
  groups <- dplyr::bind_rows(lapply(seq_along(merged), function(i) {
    selected <- unusual & (owner[nodes] %in% i)
    if (!any(selected)) return(NULL)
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
      Clusters = list(sort(unique(df_Individual$Cluster[complete_rows][selected]))),
      NodeClusters = list(sort(unique(node_clusters[merged[[i]]]))),
      NearestCluster = if (is.na(nearest)) NA_integer_ else as.integer(names(cluster_profiles)[nearest]),
      Spread = .SOMMeanPairwiseDistance(member_z),
      MeanZ = list(profile), MedianZ = list(apply(member_z, 2, stats::median)),
      TrainingClusterMeanZ = list(reference_profile),
      DifferenceZ = list(profile - reference_profile), Candidate = candidate,
      Label = paste0(if (candidate) "candidate new phenotype" else "unusual-profile cluster on the map",
        " (n=", sum(selected), ")"))
  }))
  if (!nrow(groups)) groups <- tibble::tibble(Group = integer(), Nodes = list(), N = integer(),
    Members = list(), ShareOfUnusual = numeric(), Clusters = list(), NodeClusters = list(), NearestCluster = integer(),
    Spread = numeric(),
    MeanZ = list(), MedianZ = list(), TrainingClusterMeanZ = list(), DifferenceZ = list(),
    Candidate = logical(), Label = character())
  candidate <- nrow(groups) > 0 && any(groups$Candidate)
  reference_n <- if (isTRUE(df_Training[["summary"]])) df_Training$n else sum(is.finite(df_Training$SOM_Distance))
  # chance_rate is attainable, so recover its integer rank without rounding down twice.
  rank_k <- round(chance_rate * (reference_n + 1))
  excess_p <- if (length(unusual)) .SOMBetaBinomialTail(sum(unusual),
    length(unusual), rank_k, reference_n + 1 - rank_k) else NA_real_
  overall <- tibble::tibble(N = length(unusual), UnusualN = sum(unusual),
    ExpectedN = length(unusual) * chance_rate, P = excess_p, Excess = !is.na(excess_p) & excess_p < .05)
  list(groups = groups, neighbourhood_tests = tests, overall_excess = overall,
    verdict = paste(if (candidate) paste(groups$Label[groups$Candidate], collapse = ", ")
      else "no candidate new phenotype",
      if (overall$Excess) "more unusual profiles than expected by chance"
      else "no excess of unusual profiles", sep = "; "))
}

#' Cross-fitted SOM distance calibration
#'
#' Supplies reference distances for the cross-fitted empirical novelty p-value
#' (conformal-style). The default caller uses five balanced folds. Preprocessing,
#' grid size/topology and epochs are fixed; maps alone are refitted on the
#' non-held-out rows. No mixture is fitted within these folds. Projected people
#' use the final full-data map, so split-conformal finite-sample validity is
#' not guaranteed and calibration is empirical.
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
    codebooks <- vector("list", folds)
    for (i in seq_len(folds)) {
      held_out <- fold == i
      training <- zmat[!held_out, , drop = FALSE]
      init <- training[sample.int(nrow(training), nrow(grid$pts),
        replace = nrow(training) < nrow(grid$pts)), , drop = FALSE]
      model <- kohonen::supersom(list(training), grid = grid, init = list(init),
        mode = "batch", rlen = epochs, keep.data = FALSE, cores = 1L)
      codes <- as.matrix(model$codes[[1]])
      codebooks[[i]] <- .ClusterParameterMatrix(codes)
      mapped <- kohonen::map(model, newdata = zmat[held_out, , drop = FALSE])
      residual[held_out, ] <- zmat[held_out, , drop = FALSE] - codes[mapped$unit.classif, , drop = FALSE]
    }
    # Reuse the residual representation and variable-summary machinery.
    residuals <- .SOMResiduals(residual, matrix(0, 1L, ncol(zmat)),
      rep(1L, nrow(zmat)), variables, row_ids)
    list(fold = fold, distance = sqrt(rowSums(residual^2)), residuals = residuals,
      codebooks = codebooks)
  })
}

#' Summaries of the selected training distance reference
#' @param individual Row-aligned training table with a selected `SOM_Distance`.
#' @return A list with finite `distance`, overall `mean`, `sd`, `summary`
#'   quantiles, and `by_cluster` mean, standard deviation and p90/p95/p99.
#' @noRd
.SOMDistanceSummary <- function(individual) {
  if (is.null(individual$SOM_Distance)) individual$SOM_Distance <- individual$SOM_Distance_CrossFit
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
  list(distance = distance, mean = if (length(distance)) mean(distance) else NA_real_, sd = stats::sd(distance),
    summary = summary, by_cluster = by_cluster)
}

#' Merge significant neighbourhoods by adjacent centre nodes
#' @param centres Significant neighbourhood centre node indices.
#' @param neighbourhoods Node-index lists, indexed by centre node.
#' @param adjacent Logical centre-node adjacency matrix.
#' @param return_centres Return centre components rather than node unions.
#' @return A list of sorted neighbourhood-node unions, one per connected
#'   component of significant centres. Shared outer nodes alone never merge groups.
#' @noRd
.SOMMergeNeighbourhoods <- function(centres, neighbourhoods, adjacent, return_centres = FALSE) {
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
    merged[[length(merged) + 1L]] <- if (return_centres) sort(component) else
      sort(unique(unlist(neighbourhoods[component])))
  }
  merged
}

#' Descriptive distance diagnostics across held-out SOM folds
#' @param distance Cross-fitted Euclidean distances in complete-row order.
#' @param fold Cross-fitting fold identifier for each distance.
#' @return A tibble with `Fold`, held-out `N`, remaining `ReferenceN`,
#'   `DistanceShift` (probability of superiority, half weight for ties) and
#'   `DistanceDistribution` (KS D). Folds are dependent; these are descriptive
#'   diagnostics, not no-shift ranges, independent experiments or confidence intervals.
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

#' Size-matched effects conditional on the training reference
#' @param distance Selected row-aligned training distances.
#' @param nodes Training best-matching nodes, aligned with distance.
#' @param clusters Reported training clusters, aligned with distance.
#' @param projected_n Number of complete projected people.
#' @param chance_rate Attainable unusual-profile chance rate.
#' @param resamples Number of independent replacement sample pairs.
#' @param seed Independent seed, with caller RNG state restored.
#' @param group_screen_alpha Optional nominal screen, used to obtain the exact
#'   attainable rank; when omitted, recover the rank from chance_rate.
#' @return A tibble with NoShiftLow, NoShiftHigh and NoShiftMedian in the five
#'   cohort-effect row order. Ranges condition on training, excluding map-training
#'   uncertainty. Unusual share uses beta-binomial predictive draws; the other
#'   effects share replacement person counts within each draw.
#' @noRd
.SOMSizeMatchedBenchmark <- function(distance, nodes, clusters, projected_n,
    chance_rate, resamples = 500L, seed = 23492L, group_screen_alpha = NULL) {
  if (length(resamples) != 1L || !is.numeric(resamples) || !is.finite(resamples) ||
      resamples < 1 || resamples != floor(resamples)) stop("benchmark_resamples must be a positive integer.")
  if (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed) || seed < 0 ||
      seed > .Machine$integer.max || seed != floor(seed)) stop("seed_benchmark must be a valid integer seed.")
  keep <- is.finite(distance) & !is.na(nodes)
  distance <- distance[keep]
  nodes <- nodes[keep]
  clusters <- clusters[keep]
  n <- as.double(length(distance))
  m <- projected_n
  if (!n || !is.finite(m) || m < 1) {
    return(tibble::tibble(NoShiftLow = rep(NA_real_, 5),
      NoShiftHigh = NA_real_, NoShiftMedian = NA_real_))
  }
  ord <- order(distance)
  ends <- which(!duplicated(distance[ord], fromLast = TRUE))
  probability <- rep(1 / n, n)
  effects <- .WithClusterSeed(seed, {
    result <- matrix(NA_real_, resamples, 5L)
    for (i in seq_len(resamples)) {
      a <- as.numeric(stats::rmultinom(1L, n, probability))
      b <- as.numeric(stats::rmultinom(1L, m, probability))
      ac <- cumsum(a[ord])[ends]
      bc <- cumsum(b[ord])[ends]
      ah <- diff(c(0, ac))
      bh <- diff(c(0, bc))
      result[i, 1] <- sum(bh * (ac - .5 * ah)) / (n * m)
      result[i, 2] <- max(abs(ac / n - bc / m))
      result[i, 3] <- stats::rbinom(1L, m, chance_rate) / m - chance_rate
      node_counts <- rowsum(cbind(a, b), nodes, reorder = FALSE)
      result[i, 4] <- .NodeOccupancyJSD(node_counts[, 1], node_counts[, 2])
      valid <- !is.na(clusters)
      if (any(valid)) {
        cluster_counts <- rowsum(cbind(a[valid], b[valid]), clusters[valid], reorder = FALSE)
        result[i, 5] <- .NodeOccupancyJSD(cluster_counts[, 1], cluster_counts[, 2])
      }
    }
    result
  })
  rank_k <- if (is.null(group_screen_alpha)) round(chance_rate * (n + 1)) else
    floor(group_screen_alpha * (n + 1))
  # Keep the original binomial RNG consumption above so all four replacement
  # effects remain bit-for-bit unchanged. Predictive draws use a separate stream.
  effects[, 3] <- .WithClusterSeed((as.double(seed) + 1) %% (.Machine$integer.max + 1), {
    rates <- if (rank_k == 0) rep(0, resamples) else
      stats::rbeta(resamples, rank_k, n + 1 - rank_k)
    stats::rbinom(resamples, m, rates) / m - chance_rate
  })
  Quantile <- function(x, p) {
    if (!any(is.finite(x))) return(NA_real_)
    unname(stats::quantile(x[is.finite(x)], p, type = 7))
  }
  tibble::tibble(
    NoShiftLow = c(Quantile(effects[, 1], .025), 0,
      Quantile(effects[, 3], .025), 0, 0),
    NoShiftHigh = vapply(seq_len(5L), function(i)
      Quantile(effects[, i], if (i %in% c(1L, 3L)) .975 else .95), numeric(1)),
    NoShiftMedian = vapply(seq_len(5L), function(i) Quantile(effects[, i], .5), numeric(1)))
}

#' Apply cross-screen recurrence to qualifying, exclusive groups
#' @param groups Group table at one screen; Candidate initially means qualifying.
#' @param screens Named list of group tables at all available numeric screens.
#' @param min_screens Required distinct supporting screens.
#' @param min_overlap Intersection divided by the smaller group membership.
#' @return The group table with recurring Candidate, numeric-list
#'   ScreensSupported, integer NScreens, and updated Label.
#' @noRd
.SOMRecurringGroups <- function(groups, screens, min_screens, min_overlap) {
  qualifying <- groups$Candidate
  groups$ScreensSupported <- lapply(seq_len(nrow(groups)), function(i) {
    if (!qualifying[i]) return(numeric())
    members <- groups$Members[[i]]
    supported <- vapply(screens, function(df_Groups) {
      any(vapply(which(df_Groups$Candidate), function(j) {
        other <- df_Groups$Members[[j]]
        length(intersect(members, other)) / min(length(members), length(other)) >= min_overlap
      }, logical(1)))
    }, logical(1))
    as.numeric(names(screens)[supported])
  })
  groups$NScreens <- lengths(groups$ScreensSupported)
  groups$Candidate <- qualifying & groups$NScreens >= min_screens
  groups$Label <- as.character(ifelse(groups$Candidate, paste0("candidate new phenotype (n=", groups$N, ")"),
    ifelse(!qualifying, "unusual-profile group, below minimum size",
      ifelse(groups$NScreens == 1L, "unusual-profile group, found at one screen level",
        paste0("unusual-profile group, found at ", groups$NScreens, " screen levels")))))
  groups
}

#' Screen exclusive SOM groups and require recurrence
#' @param individual Projected individual table.
#' @param zmat Complete projected standardized matrix.
#' @param complete_rows Complete projected row selector.
#' @param object Frozen fitted SOM model.
#' @param training Selected-reference training table.
#' @param alpha Main screen threshold.
#' @param min_screen_alpha Internal lower screen bound, independent of person-fit thresholds.
#' @param min_n Minimum exclusive group size.
#' @param min_screens Required distinct screens (positive integer).
#' @param min_overlap Required overlap of the smaller membership, in (0, 1].
#' @return NoveltyGroups with main-screen recurring groups, neighbourhood_tests,
#'   overall_excess, screen_sensitivity and a people-led verdict. Sensitivity
#'   retains qualifying CandidateN/MemberN/Members and adds RecurringCandidateN,
#'   RecurringMemberN and RecurringMembers.
#' @noRd
.SOMScreenGroups <- function(individual, zmat, complete_rows, object, training,
    alpha, min_screen_alpha, min_n, min_screens = 2L, min_overlap = .5) {
  if (length(min_screens) != 1L || !is.numeric(min_screens) || !is.finite(min_screens) ||
      min_screens < 1 || min_screens != floor(min_screens)) stop("novel_group_min_screens must be a positive integer.")
  if (length(min_overlap) != 1L || !is.numeric(min_overlap) || !is.finite(min_overlap) ||
      min_overlap <= 0 || min_overlap > 1) stop("novel_group_min_overlap must be in (0, 1].")
  levels <- sort(unique(c(.01, .05, .10, alpha)))
  levels <- levels[levels >= min_screen_alpha]
  screens <- lapply(levels, function(level) {
    df_Individual <- individual
    df_Training <- training
    df_Individual$Flag_Unusual <- df_Individual$NoveltyP <= level
    if (isTRUE(training[["summary"]])) {
      df_Individual$Flag_Unusual <- individual$.ScreenScore > training$projection_boundaries[[as.character(level)]]
      df_Training$node_hits <- training$node_unusual[[as.character(level)]]
      if (is.null(df_Training$node_hits)) stop("Group-screen threshold was not exported; re-export the full model with this threshold.", call. = FALSE)
    } else df_Training$Flag_Unusual <- .SOMTrainingConformalP(df_Training$SOM_Distance) <= level
    .SOMNoveltyGroups(df_Individual, zmat, complete_rows, object, min_n,
      df_Training, .SOMChanceRate(level, if (isTRUE(training[["summary"]])) training$n else sum(is.finite(training$SOM_Distance))))
  })
  names(screens) <- as.character(levels)
  tables <- lapply(screens, function(x) x$groups)
  recurring <- lapply(tables, .SOMRecurringGroups, screens = tables,
    min_screens = min_screens, min_overlap = min_overlap)
  main <- which(levels == alpha)
  result <- screens[[main]]
  result$groups <- recurring[[main]]
  result$screen_sensitivity <- dplyr::bind_rows(lapply(seq_along(levels), function(i) {
    members <- sort(unique(unlist(tables[[i]]$Members[tables[[i]]$Candidate])))
    recurrent <- sort(unique(unlist(recurring[[i]]$Members[recurring[[i]]$Candidate])))
    tibble::tibble(GroupScreenAlpha = levels[i], CandidateN = sum(tables[[i]]$Candidate),
      MemberN = length(members), Members = list(members),
      RecurringCandidateN = sum(recurring[[i]]$Candidate),
      RecurringMemberN = length(recurrent), RecurringMembers = list(recurrent))
  }))
  members <- unique(unlist(result$groups$Members[result$groups$Candidate]))
  total <- length(individual$SOM_Node[complete_rows])
  result$verdict <- sprintf("%d people (%.1f%% of complete people) in %d recurring candidate groups",
    length(members), if (total) 100 * length(members) / total else 0, sum(result$groups$Candidate))
  if (length(levels) < min_screens) result$verdict <- paste0(result$verdict,
    "; recurrence requires ", min_screens, " screens but only ", length(levels), " are available")
  result
}

#' Exclusive ownership of nodes covered by significant neighbourhoods
#' @param components Lists of centre indices in group-number order.
#' @param neighbourhoods Node-index lists indexed by centre.
#' @param holm_p Centre-indexed adjusted p-values.
#' @param n_nodes Number of map nodes.
#' @return Integer group per covered node, NA otherwise; ties use the lower group.
#' @noRd
.SOMGroupOwnership <- function(components, neighbourhoods, holm_p, n_nodes) {
  owner <- rep(NA_integer_, n_nodes)
  best_p <- rep(Inf, n_nodes)
  for (i in seq_along(components)) {
    for (centre in components[[i]]) {
      covered <- neighbourhoods[[centre]]
      improve <- holm_p[centre] < best_p[covered]
      owner[covered[improve]] <- i
      best_p[covered[improve]] <- holm_p[centre]
    }
  }
  owner
}


#' Resolve finite-reference distance-fit rules
#' @param n_ref Number of finite cross-fitted training distances.
#' @param unusual_alpha,outlier_alpha Requested person-level distance thresholds.
#' @param training Whether p-values rank training rows against their peers.
#' @param inform Emit the finite-resolution fallback message.
#' @return List: unusual_alpha/outlier_alpha (requested thresholds), n_ref
#'   (reference count), minimum_p (projected resolution), unusual_cutoff and
#'   outlier_cutoff (effective thresholds), and unusual_rule/outlier_rule
#'   (explicit interpretations). Below resolution, the minimum-p tail is used.
#' @noRd
.SOMDistancePolicy <- function(n_ref, unusual_alpha = .01, outlier_alpha = .001,
    training = FALSE, inform = TRUE) {
  for (name in c("unusual_alpha", "outlier_alpha")) {
    value <- get(name)
    if (length(value) != 1L || !is.numeric(value) || !is.finite(value) || value <= 0 || value >= 1)
      stop(name, " must be a finite number in (0, 1).", call. = FALSE)
  }
  if (outlier_alpha > unusual_alpha) stop("outlier_alpha must be <= unusual_alpha.", call. = FALSE)
  minimum <- if (n_ref > 0L) 1 / (n_ref + 1) else NA_real_
  rank_minimum <- if (training && n_ref > 0L) 1 / n_ref else minimum
  fallback <- c(Unusual = is.finite(minimum) && unusual_alpha < minimum,
    Outlier = is.finite(minimum) && outlier_alpha < minimum)
  if (inform && any(fallback)) message("Distance-fit resolution: ",
    paste(names(fallback)[fallback], collapse = " and "), " alpha below 1 / (n_ref + 1) = ",
    signif(minimum, 4), "; using the minimum NoveltyP tail (more unusual than every cross-fitted reference score for projection).")
  list(unusual_alpha = unusual_alpha, outlier_alpha = outlier_alpha,
    n_ref = as.integer(n_ref), minimum_p = minimum,
    unusual_cutoff = if (fallback[["Unusual"]]) rank_minimum else unusual_alpha,
    outlier_cutoff = if (fallback[["Outlier"]]) rank_minimum else outlier_alpha,
    unusual_rule = if (fallback[["Unusual"]]) "minimum NoveltyP tail" else "NoveltyP <= unusual_alpha",
    outlier_rule = if (fallback[["Outlier"]]) "minimum NoveltyP tail" else "NoveltyP <= outlier_alpha")
}

#' Separate SOM distance fit and membership, then combine with group precedence
#' @param people Row-aligned person table with NoveltyP and mapped node.
#' @param policy Resolved distance policy from .SOMDistancePolicy().
#' @param probabilities Whether membership is assessed using saved boundary flags.
#' @param training Keep training flags absent; classify using training ranks.
#' @return Person table with DistanceFit, Membership and combined FitClass;
#'   projected Flag_Outlier follows the resolved distance policy.
#' @noRd
.SOMPersonFit <- function(people, policy, probabilities, training = FALSE) {
  mapped <- !is.na(people$SOM_Node)
  p <- people$NoveltyP
  outlier <- is.finite(p) & p <= policy$outlier_cutoff
  unusual <- is.finite(p) & p <= policy$unusual_cutoff
  people$DistanceFit <- factor(ifelse(!mapped, NA_character_,
    ifelse(outlier, "Outlier", ifelse(unusual, "Unusual", "Typical"))),
    levels = c("Typical", "Unusual", "Outlier"))
  people$Membership <- factor(ifelse(!mapped, NA_character_, if (!probabilities) "Not assessed" else
    ifelse(people$Flag_BoundaryParticipant %in% TRUE, "Uncertain", "Clear")),
    levels = c("Clear", "Uncertain", "Not assessed"))
  people$FitClass <- .SOMFitClass(mapped, outlier, people[["Flag_NewGroupMember"]],
    if (probabilities) people$Flag_BoundaryParticipant else NULL, unusual = unusual)
  people$FitSummary <- .ClusterFitSummary(people$DistanceFit, people$Membership)
  if (!training) people$Flag_Outlier <- ifelse(mapped, outlier, NA)
  people
}

#' Plain-language summary of both person-level questions
#' @param distance DistanceFit factor (Typical, Unusual, Outlier; NA = unmapped).
#' @param membership Membership factor (Clear, Uncertain, Not assessed).
#' @return Factor combining which-cluster and how-far answers, with every
#'   combination kept as a level. Unlike FitClass it does not let one answer
#'   hide the other, e.g. a clear member who is far from the map.
#' @noRd
.ClusterFitSummary <- function(distance, membership) {
  who <- c(Clear = "Clear member", Uncertain = "Between clusters", `Not assessed` = "Assigned")
  how <- c(Typical = "typical distance", Unusual = "far from map", Outlier = "very far from map")
  levels <- c(as.vector(t(outer(who, how, paste, sep = ", "))), "Not mapped")
  out <- paste(who[as.character(membership)], how[as.character(distance)], sep = ", ")
  out[is.na(distance) | is.na(membership)] <- "Not mapped"
  factor(out, levels = levels)
}

#' Cross-tabulate distance fit and membership with explicit unmapped counts
#' @param people Person table with DistanceFit and Membership.
#' @return Five-row tibble (Typical, Unusual, Outlier, Not mapped, Total) with
#'   integer Clear, Uncertain, Not assessed and Total columns. Unmapped people
#'   occupy the Not mapped/Not assessed cell; their person-level Membership stays NA.
#' @noRd
.ClusterPersonFitTable <- function(people) {
  distance <- factor(people$DistanceFit, levels = c("Typical", "Unusual", "Outlier"))
  membership <- factor(people$Membership, levels = c("Clear", "Uncertain", "Not assessed"))
  counts <- table(distance, membership)
  result <- tibble::tibble(DistanceFit = c(levels(distance), "Not mapped", "Total"))
  unmapped <- as.integer(sum(is.na(people$Cluster)))
  for (name in levels(membership)) {
    values <- c(as.integer(counts[, name]), if (name == "Not assessed") unmapped else 0L)
    result[[name]] <- c(values, as.integer(sum(values)))
  }
  result$Total <- as.integer(rowSums(as.matrix(result[-1])))
  result
}


#' Identify SOM workflows with mixture probabilities
#' @param object SOM model or projection with step-specific metadata.
#' @return TRUE only for SOM + Mclust; hard node-clustering workflows are FALSE.
#' @noRd
.SOMAssessesMembership <- function(object) {
  !is.null(object$ModelInfo_MClust) && is.null(object$ModelInfo_HDBSCAN) &&
    is.null(object$ModelInfo_KMeans) && is.null(object$ModelInfo_Hierarchical)
}
