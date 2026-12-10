#' Add a cohort-independent classification from frozen person diagnostics
#' @noRd
.ProjectionPersonFit <- function(df_People) {
  if (!all(c("DistanceFit", "Membership") %in% names(df_People))) return(df_People)
  fit <- rep("Good fit", nrow(df_People))
  fit[df_People$Membership %in% "Uncertain"] <- "Uncertain membership"
  fit[df_People$DistanceFit %in% "Unusual"] <- "Unusual profile"
  fit[df_People$DistanceFit %in% "Outlier"] <- "Outlier"
  fit[is.na(df_People$DistanceFit)] <- "Not mapped"
  df_People$FitClass_Person <- factor(fit, levels = c("Good fit", "Uncertain membership",
    "Unusual profile", "Outlier", "Not mapped"))
  df_People
}

#' Record the procedures actually used by the full SOM projection
#' @noRd
.SOMProjectionReviewSettings <- function(object, training, projected_n, benchmark_resamples,
    seed_benchmark, group_screen_alpha, novel_group_min_n, novel_group_min_screens,
    novel_group_min_overlap, structure = NULL) {
  levels <- sort(unique(c(.01, .05, .10, group_screen_alpha)))
  list(
    no_shift = list(resamples = as.integer(benchmark_resamples), seed = seed_benchmark,
      replacement = TRUE, reference = "Cross-fitted training distances; full-map training node and cluster assignments",
      reference_n = sum(is.finite(training$SOM_Distance)), projected_n = projected_n,
      size_matching = "Two independent multinomial replacement samples of reference_n and projected_n from the training reference",
      unusual_share = "Beta(k, n + 1 - k) predictive rate then Binomial(projected_n, rate), k = floor(group_screen_alpha * (n + 1)); k = 0 is a point mass at zero",
      quantile_type = 7L, two_sided_effects = c("Distance shift", "Excess share below group-screen alpha"),
      two_sided_probs = c(.025, .975), one_sided_low = 0, one_sided_high_prob = .95,
      median_prob = .5, refit_preprocessing = FALSE, refit_map = FALSE, refit_mixture = FALSE,
      structure = if (is.null(structure)) NULL else list(replacement = FALSE,
        reference = "Full-model training z-scores", splits = structure$no_shift$n_splits,
        size_a = structure$no_shift$size_a, size_b = structure$no_shift$size_b,
        size_matching = "Split training in the A:B comparison size ratio, with each part at least two people",
        low = 0, high_prob = structure$no_shift$probs, median_prob = .5)),
    novel_group = list(radius = 1.01, distance = "Euclidean distance between map centres",
      include_centre = FALSE, screen_levels = levels, group_screen_alpha = group_screen_alpha,
      beta_binomial_prior_strength = 10, prior_mean = "Attainable cross-fitted novelty chance rate at each screen level",
      holm_family = "All map-node neighbourhood tests, separately within each screening level",
      holm_alpha = .05, merge = "Adjacent significant centre nodes only",
      ownership = "Lowest covering significant neighbourhood Holm P, then lowest group number; exclusive, without reassignment from undersized groups",
      min_screens = novel_group_min_screens, min_overlap = novel_group_min_overlap,
      overlap = "Intersection divided by the smaller group membership; qualifying groups include the main screen",
      min_n = novel_group_min_n, min_n_rationale = "Configurable pragmatic small-group safeguard; no calibrated power or error-rate guarantee"))
}
