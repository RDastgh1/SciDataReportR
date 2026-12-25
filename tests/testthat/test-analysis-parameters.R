test_that("missingness uses original counts and preserves percentage calls", {
  df_Test <- data.frame(a = c(1:699, rep(NA_real_, 301)), b = c(1:700, rep(NA_real_, 300)),
    c = rep(NA_real_, 1000))
  result <- AssessFeatureMissingness(df_Test, max_missing = .30, intensity_heuristic = FALSE)
  expect_identical(result$summary$Flagged, c(TRUE, FALSE, TRUE))
  expect_warning(old <- AssessFeatureMissingness(df_Test, missing_threshold = .30,
    intensity_heuristic = FALSE), "deprecated")
  expect_equal(result$summary, old$summary)
  expect_error(AssessFeatureMissingness(df_Test, max_missing = .4, missing_threshold = .5), "only one")
  skip_if_not_installed("summarytools")
  current <- CreateSummaryTable(df_Test, Output = "data", digits = 0, max_missing = .30)
  expect_identical(current$FlagMissing, c(TRUE, FALSE, TRUE))
  expect_warning(old <- CreateSummaryTable(df_Test, Output = "data", digits = 0,
    MissingThreshold = 70), "deprecated")
  expect_equal(old, current)
  expect_false(any(CreateSummaryTable(df_Test, Output = "data", max_missing = 1)$FlagMissing))
})

test_that("old component counts and percentage cutoffs still reproduce fits", {
  df_Test <- data.frame(a = ordered(rep(1:3, each = 8)), b = factor(rep(1:2, 12)),
    c = factor(rep(1:4, 6)))
  set.seed(42)
  fit <- MCA_CreateObject(df_Test, names(df_Test), variance_threshold = .75)
  set.seed(42)
  expect_warning(old <- MCA_CreateObject(df_Test, names(df_Test), NULL, 75), "deprecated")
  expect_equal(old$Scores$coord, fit$Scores$coord)
  expect_error(MCA_CreateObject(df_Test, names(df_Test), variance_threshold = 75), "proportion")
  expect_error(PCA_CreateObject(iris, names(iris)[1:4], n_components = 1.5), "integer")
  expect_error(PCA_CreateObject(iris, names(iris)[1:4], n_components = 2, numComponents = 2), "only one")
  expect_warning(old <- PCA_CreateObject(iris, names(iris)[1:4], numComponents = 2), "deprecated")
  expect_equal(old$Scores, PCA_CreateObject(iris, names(iris)[1:4], n_components = 2)$Scores)
  expect_error(CreateClusterModel_PCA_KMeans(iris, n_components = 2, components = 3), "only one")
  expect_error(PlotVolcanoEffects(iris, adjust_method = "none", AdjustMethod = "BH"), "only one")
  expect_error(PlotTimeSwimmer(iris, time_var = "a", Time = "b"), "only one")
  expect_error(PlotEmbedding(NULL, Components = 1:2, component_indices = 1:2), "only one")
  expect_error(Merge_Detail(NULL, TopN = 2, top_n = 2), "only one")
})

test_that("ordered levels use ranks even when codes are uneven and projection levels differ", {
  df_Test <- iris[1:4]
  df_Test$severity <- ordered(rep(c("low", "medium", "high"), 50), c("low","medium","high"))
  attr(df_Test$severity, "scidr_ordinal_scores") <- c(low = 0, medium = 2, high = 10)
  vars_panel <- names(df_Test)
  df_Ranks <- ConvertOrdinalToNumeric(df_Test)
  expect_equal(as.numeric(df_Ranks$severity), rep(1:3, 50))
  Fit <- function(x) PCA_CreateObject(x, vars_panel, Mode = "omics", backend = "prcomp",
    rotate = "none", n_components = 2, Ordinal = TRUE)
  fit <- Fit(df_Test)
  expect_equal(fit$Scores, Fit(df_Ranks)$Scores)
  expect_identical(fit$CombinedData$severity, df_Test$severity)
  df_New <- df_Test[c(3,1,6), ]
  df_New$severity <- ordered(as.character(df_New$severity), c("high","low"))
  result <- PCA_Project(df_New, PCAInput = fit)
  expected <- PCA_Project(df_Ranks[c(3,1,6), ], PCAInput = fit)
  expect_equal(result$Scores, expected$Scores)
  expect_identical(result$CombinedData$severity, df_New$severity)
  z <- ZScore_CreateObject(df_Test, vars_panel)
  projected <- ZScore_Project(df_New, parameters = z$Parameters)
  expect_equal(as.numeric(projected$ZScores$Z_severity), as.numeric(z$ZScores$Z_severity[c(3,1,6)]))
  df_New$severity <- ordered(c("new", "low","high"))
  expect_error(PCA_Project(df_New, PCAInput = fit), "Unknown ordinal level")
  expect_error(PCA_CreateObject(df_Test, vars_panel, Ordinal = TRUE,
    TreatOrdinalAs = "Exclude"), "only one")
})

test_that("numeric clustering preserves ordered input and freezes ranks", {
  df_Test <- iris[1:4]
  df_Test$severity <- ordered(rep(1:3, 50))
  fit <- CreateClusterModel_KMeans(df_Test, names(df_Test), method = "finalize", final_k = 2)
  expect_true(is.ordered(fit$DataWithClusters$severity))
  df_New <- df_Test[c(3, 1, 6, 4), ]
  df_New$severity <- droplevels(df_New$severity)
  expect_no_warning(result <- Cluster_Project(fit, df_New))
  expect_true(is.ordered(result$DataWithClusters$severity))
  shared <- Cluster_CreateShareableModel(fit)
  shared_result <- Cluster_Project(shared, df_New)
  expect_equal(shared_result$DataWithClusters$Cluster, result$DataWithClusters$Cluster)
  expect_equal(as.character(result$DataWithClusters$Cluster), as.character(fit$DataWithClusters$Cluster[c(3, 1, 6, 4)]))
})

test_that("legacy corrections keep each method and the pairwise default is raw", {
  set.seed(219)
  df_Test <- data.frame(g = factor(rep(c("A","B","C"), 30)), x = rnorm(90),
    y = rnorm(90), z = rnorm(90))
  expect_warning(old <- MakePairwiseHeatmap(df_Test, "g", c("x","y"), "A",
    p_adjust_method = "holm"), "deprecated")
  current <- MakePairwiseHeatmap(df_Test, "g", c("x","y"), "A", adjust_method = "holm")
  expect_equal(current$Results$AdjustedPValue, old$Results$AdjustedPValue)
  raw <- MakePairwiseHeatmap(df_Test, "g", c("x","y"), "A")
  expect_equal(raw$Results$AdjustedPValue, raw$Results$PValue)
  expect_warning(beta <- PlotBetaProfile(df_Test, c("x","y"), "z", AdjustMethod = "bonferroni"), "deprecated")
  expect_equal(beta$Results$AdjustedPValue, stats::p.adjust(beta$Results$PValue, "bonferroni"))
})

test_that("codebook order determines ranks across numeric analyses", {
  df_Codebook <- data.frame(Variable = "severity", Recode = "Yes",
    Code = "0=Mild;2=Moderate;10=Severe", Type = "Ordinal", Label = "Clinical severity")
  df_Test <- RevalueData(data.frame(severity = rep(c(10, 0, 2, NA_real_), 20)), df_Codebook)$RevaluedData
  df_Test$group <- factor(rep(c("A", "B"), each = 40))
  df_Test$marker <- sin(seq_len(80))
  df_Ranks <- ConvertOrdinalToNumeric(df_Test)
  expect_identical(as.numeric(df_Ranks$severity), rep(c(3, 1, 2, NA_real_), 20))
  expect_identical(sjlabelled::get_label(df_Ranks$severity), "Clinical severity")
  for (fun in list(PlotPointCorrelationsHeatmap, PlotAnovaRelationshipsMatrix)) {
    actual <- fun(df_Test, CatVars = "group", ContVars = "severity", Ordinal = TRUE)
    expected <- fun(df_Ranks, CatVars = "group", ContVars = "severity")
    expect_true(any(is.finite(actual$Results$PValue)))
    expect_equal(actual$Results$PValue, expected$Results$PValue)
  }
  fit <- PlotDirectionalHeatmaps(df_Test, predictor_vars = "marker",
    outcome_vars = "severity", TreatOrdinalAs = "Continuous")
  expect_true(any(is.finite(fit$Results$PValue)))
  expect_equal(fit$Results$PValue, PlotDirectionalHeatmaps(df_Ranks,
    predictor_vars = "marker", outcome_vars = "severity")$Results$PValue)
})
