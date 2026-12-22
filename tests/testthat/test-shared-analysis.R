test_that("scores reproduce scale and prcomp and survive serialization", {
  df_x <- data.frame(id = 1:150, iris, clinical = NA_real_, empty = NA_real_, constant = 1)
  v <- names(iris)[1:4]
  fit <- CreateFeatureSetScoreObj(df_x, list(A = c(v, v[1], "empty", "constant", "unknown"), B = v[1:2]), "id", c("mean_z", "pca"),
    reference = c(A = 8, B = 2), codebook = data.frame(Variable = "A", Label = "Flower")
  )
  expect_equal(fit$Scores$A_mean_z, unname(rowMeans(scale(iris[v]))))
  pc <- prcomp(iris[v], scale. = TRUE)
  expect_equal(fit$Scores$A_pca, unname(pc$x[, 1] * sign(sum(pc$rotation[, 1]))))
  expect_equal(fit$Coverage$Coverage, c(.5, 1))
  expect_equal(nrow(fit$ExcludedFeatures), 4)
  expect_match(fit$Codebook$Label[1], "Flower")
  fn_fit <- tempfile()
  saveRDS(fit, fn_fit)
  idx <- c(23, 2, 1)
  projected <- ProjectFeatureSetScores(readRDS(fn_fit), df_x[idx, rev(names(df_x))])
  expect_equal(projected$Scores, fit$Scores[idx, ])
  expect_error(ProjectFeatureSetScores(fit, df_x[c(1, 1), ]), "unique")
  expect_equal(nrow(fit$MethodAgreement), 2)
  invisible(lapply(fit$Plots, ggplot2::ggplot_build))
})

test_that("missingness thresholds are pre-imputation", {
  df_x <- data.frame(a = c(1:3, NA), b = c(2, 1, NA, NA), c = 1:4)
  df_sets <- data.frame(FeatureSet = c("A", "A", "B"), Variable = c("a", "b", "c"))
  fit <- CreateFeatureSetScoreObj(df_x, df_sets, min_observed = .5, MissingDataStrategy = "impute")
  expect_equal(fit$ParticipantCoverage$Imputed, c(0, 0, 1, 2))
  expect_true(is.na(fit$Scores$A_mean_z[4]))
  expect_equal(fit$ExcludedSets$FeatureSet, "B")
  expect_equal(ProjectFeatureSetScores(fit, df_x[3, ])$Scores$A_mean_z, fit$Scores$A_mean_z[3])
  expect_equal(CreateFeatureSetScoreObj(df_x, df_sets, min_observed = .5)$Scores$A_mean_z[3], 1)
  expect_true(is.na(CreateFeatureSetScoreObj(df_x, df_sets, MissingDataStrategy = "complete")$Scores$A_mean_z[3]))
  data("SampleData", package = "SciDataReportR")
  expect_equal(nrow(CreateFeatureSetScoreObj(SampleData, list(Panel = c("AXL", "Adiponectin")))$Scores), nrow(SampleData))
})

test_that("ssGSEA matches GSVA with tied ranks and independent projection", {
  skip_if_not_installed("GSVA", "1.50.0")
  set.seed(8)
  df_x <- as.data.frame(matrix(sample(1:10, 200, TRUE), 20))
  sets <- list(A = names(df_x)[1:4], B = names(df_x)[4:7])
  fit <- CreateFeatureSetScoreObj(df_x, sets, methods = "ssgsea", variables = names(df_x))
  direct <- GSVA::gsva(GSVA::ssgseaParam(t(as.matrix(df_x)), sets, normalize = FALSE), verbose = FALSE)
  expect_equal(fit$Scores$A_ssgsea, unname(direct["A", ]))
  expect_equal(ProjectFeatureSetScores(fit, df_x[1, ])$Scores$A_ssgsea, fit$Scores$A_ssgsea[1])
  normalized <- CreateFeatureSetScoreObj(df_x, sets, methods = "ssgsea", normalize = TRUE)
  expect_error(ProjectFeatureSetScores(normalized, df_x), "normalized")
})

test_that("effect units agree with direct regressions and forest data", {
  df_x <- mtcars
  df_x$hp[1:3] <- NA
  cb <- data.frame(Variable = "mpg", Label = "Economy", Units = "MPG")
  for (mode in c("both", "predictor", "none")) {
    v <- PlotVolcanoEffects(df_x, c("wt", "disp"), "mpg", "hp", Standardization = mode, codebook = cb)
    r <- MakeUnivariateRegressionTable(df_x, "mpg", c("wt", "disp"), "hp",
      Standardization = mode,
      standardization_sample = "model_complete", fdr_scope = "per_outcome", codebook = cb
    )
    d <- na.omit(df_x)
    if (mode != "none") d$wt <- as.numeric(scale(d$wt))
    if (mode == "both") d$mpg <- as.numeric(scale(d$mpg))
    fit <- lm(mpg ~ wt + hp, d)
    i <- match("wt", v$ResultsTable$Variable)
    expect_equal(v$ResultsTable$Effect[i], unname(coef(fit)[2]))
    expect_equal(v$ResultsTable$StdError[i], summary(fit)$coefficients[2, 2])
    expect_equal(v$ResultsTable$PValue[i], summary(lm(mpg ~ wt + hp, df_x))$coefficients[2, 4])
    expect_equal(r$Results$Estimate[1], v$ResultsTable$Effect[i])
    expect_equal(r$Results$PValueFDR, p.adjust(r$Results$PValue, "BH"))
    p <- PlotForestFromTable(v, variables = "wt")
    expect_equal(p$data$ConfLow, v$ResultsTable$ConfLow[i])
    expect_equal(p$data$N, nobs(fit))
    expect_match(p$labels$x, "Economy")
  }
  g <- MakeUnivariateRegressionTable(df_x, "am", "wt", Standardization = "predictor", Method = "logistic")
  expect_equal(g$Results$Estimate, unname(exp(coef(glm(am ~ scale(wt), df_x, family = binomial()))[2])))
})

test_that("pathway networks retain isolates and audit selection", {
  skip_if_not_installed("ggraph")
  df_members <- data.frame(set = c("A", "A", "B", "C"), id = c(1, 2, 2, 3))
  net <- CalculatePathwayOverlap(df_members, "set", "id", cluster_cutoff = .4)
  expect_equal(net$Similarity["A", "B"], .5)
  net$nodes$Size <- c(2, 1, 1)
  net$nodes$Effect <- c(-2, 1, 3)
  p <- PlotPathwayOverlapNetwork(net, layout = "circle", color_var = "Effect", size_var = "Size", edge_width = c(.2, 1), return_data = TRUE)
  expect_equal(nrow(p$nodes), 3)
  expect_equal(nrow(p$edges), 1)
  invisible(ggplot2::ggplot_build(p$Plot))
  expect_equal(PlotPathwayOverlapNetwork(net, keep_isolates = FALSE, return_data = TRUE)$Excluded, "C")
  expect_equal(PlotPathwayOverlapNetwork(net, seed = 12)$data$x, PlotPathwayOverlapNetwork(net, seed = 12)$data$x)
  df_path <- data.frame(set = letters[1:4], effect = -1:2, FDR = c(.01, .1, .2, .03), source = c("a", "a", "b", "b"))
  plots <- PlotPathwayEnrichment(df_path, "set", "effect", collection_var = "source", max_pathways = 1, wrap_width = 12, limits = CalculatePathwayLimits(df_path, "effect", color_var = "FDR"))
  expect_named(plots, c("a", "b"))
  invisible(lapply(plots, ggplot2::ggplot_build))
})

test_that("comparison excludes ambiguous keys and protects units", {
  df_x <- data.frame(Variable = c("a", "b", "c", "c", NA), Estimate = 1:5, EffectScale = "beta")
  df_y <- data.frame(Variable = c("b", "a", "d"), Estimate = c(-1, 1, 3), EffectScale = "beta")
  obj <- CompareAnalysisResults(list(A = df_x, B = df_y))
  expect_equal(nrow(obj$Duplicates), 2)
  expect_equal(nrow(obj$Missing), 1)
  expect_equal(obj$Correlations$Pairs, 2)
  expect_equal(obj$Changes$Concordant[1:2], c(TRUE, FALSE))
  df_y$EffectScale <- "OR"
  expect_error(CompareAnalysisResults(list(A = df_x, B = df_y)), "Incompatible")
})

test_that("feature-observed scaling keeps all measurements and reports the displayed units", {
  df_x <- mtcars
  df_x$hp[1:6] <- NA
  screen <- PlotVolcanoEffects(df_x, "wt", "mpg", "hp",
    Standardization = "predictor", standardization_sample = "feature_observed")
  expect_equal(screen$Metadata$EffectScaling$PredictorSD, sd(df_x$wt))
  expect_equal(screen$Metadata$EffectScaling$OutcomeSD, 1)
  fit <- lm(mpg ~ wt + hp, df_x)
  expect_equal(screen$ResultsTable$Effect, unname(coef(fit)[2] * sd(df_x$wt)))
  expect_equal(screen$ResultsTable$ConfHigh, unname(confint(fit)[2, 2] * sd(df_x$wt)))
})

test_that("weakly represented sets and cancelling loadings are visible", {
  df_x <- data.frame(a = 1:10, b = 10:1, c = c(1:3, rep(NA_real_, 7)))
  obj <- CreateFeatureSetScoreObj(df_x, list(A = c("a", "b"), B = c("a", "c")),
    methods = "pca", max_missing = .5, reference = list(A = c("a","b","d"), B = c("a","c")))
  expect_true(obj$ExplainedVariance$Ambiguous)
  expect_true(obj$ExplainedVariance$Mixed)
  expect_equal(obj$ExcludedSets$FeatureSet, "B")
  expect_equal(obj$ExcludedFeatures$Reason, "Missingness")
  expect_equal(obj$Coverage$Coverage, c(2/3, .5))
})
