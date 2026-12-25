# Construct six exact marginal p-values using orthogonal residuals.
MultipleTestingFixture <- function() {
  set.seed(521)
  g <- rep(0:1, each = 50)
  y <- as.numeric(scale(g))
  df_Test <- data.frame(g = factor(g), y = y)
  target <- c(.02, .04, .21, .47, .7, .9)
  for (i in seq_along(target)) {
    residual <- as.numeric(scale(residuals(lm(rnorm(100) ~ g))))
    df_Test[[paste0("x", i)]] <- residual + y * qt(1 - target[i] / 2, 98) / sqrt(98)
  }
  df_Test
}

test_that("compact regression estimates and BH use the same coefficients as full results", {
  df_Test <- MultipleTestingFixture()
  df_Test$cat <- factor(rep(LETTERS[1:4], 25))
  df_Test$x1 <- as.numeric(scale(residuals(lm(x1 ~ g, data = df_Test)))) +
    df_Test$y * qt(.998, 98) / sqrt(98)
  df_Test$x <- df_Test$x6
  prefix <- MultivariableRegressionTable(df_Test, "y", c("x1", "x"), standardize = FALSE)
  expected <- summary(lm(y ~ x1 + x, data = df_Test))$coefficients[-1, ]
  expect_equal(prefix$LargeTable$Estimate, unname(expected[, 1]))
  expect_equal(prefix$LargeTable$PValue, unname(expected[, 4]))
  expect_equal(prefix$LargeTable$FDR, unname(p.adjust(expected[, 4], "BH")))

  fit <- MultivariableRegressionTable(df_Test, "y", c("cat", "x1", "x2"),
    covariates = "x3", PVar = "PValueFDR")
  p <- summary(lm(y ~ cat + x1 + x2 + x3, data = df_Test))$coefficients[-1, 4]
  bh <- p.adjust(p, "BH")
  expect_equal(fit$Results$PValueFDR, unname(bh[fit$Results$Term]))
  expect_equal(fit$LargeTable$Coefficient, c("catB", "x1", "x2", "x3"))
  expect_equal(fit$LargeTable$FDR, unname(bh[fit$LargeTable$Coefficient]))
  expect_false(fit$FormattedTable[["_data"]]$Significant[2])
  expect_equal(fit$RegressionMatrix$Stars[2], "ns")
  disabled <- MultivariableRegressionTable(df_Test, "y", c("x1", "x"), FDR = FALSE)
  expect_true(all(is.na(disabled$Results$PValueFDR)))
  expect_error(MultivariableRegressionTable(df_Test, "y", "x", FDR = FALSE, PVar = "PValueFDR"), "FDR = TRUE")
})

test_that("volcano and forest preserve BH when no correction is selected", {
  df_Test <- MultipleTestingFixture()
  vars_x <- paste0("x", 1:6)
  result <- PlotVolcanoEffects(df_Test, vars_x, "y", adjust_method = "none", PVar = "PValueFDR")
  bh <- p.adjust(result$Results$PValue, "BH")
  expect_equal(bh[1:2], c(.12, .12))
  expect_equal(result$ResultsTable$FDR, bh)
  expect_equal(result$Results$PValueFDR, bh)
  expect_equal(result$Results$AdjustedPValue, result$Results$PValue)
  expect_false(any(result$RawPPlot$data$Significant))
  expect_false(any(result$ResultsTable$Significant))
  expect_true(any(result$ResultsTable$RawSignificant))
  expect_true(all(result$ResultsTable$SignificanceTier == "Not significant"))
  adjusted <- PlotVolcanoEffects(df_Test, vars_x, "y", adjust_method = "bonferroni",
    PVar = "AdjustedPValue", Pthresh = .15)
  expect_equal(adjusted$Results$PValueFDR, bh)
  expect_equal(adjusted$Results$AdjustedPValue, p.adjust(result$Results$PValue, "bonferroni"))
  expect_equal(which(adjusted$Results$Significant), 1L)
  expect_equal(which(adjusted$FDRPlot$data$Significant), 1:2)
  expect_error(PlotForestFromTable(result$ResultsTable, PVar = "PValueFDR",
    SignificantOnly = TRUE), "No estimates match")
  expect_error(MakeUnivariateRegressionTable(df_Test, "y", vars_x, PVar = "PValueFDR"), "fdr_scope")
})

test_that("partial axis overlap excludes unrequested reversed comparisons", {
  df_Test <- MultipleTestingFixture()
  for (scope in c("per_outcome", "per_predictor", "matrix")) {
    df_R <- PlotMiningMatrix(df_Test, c("x1", "x2"), c("x1", "y"),
      fdr_scope = scope, Relabel = FALSE)$Results
    expect_equal(nrow(df_R), 3L)
    family <- switch(scope, per_outcome = df_R$Outcome, per_predictor = df_R$Predictor,
      matrix = rep("all", 3))
    expect_equal(df_R$PValueFDR, ave(df_R$PValue, family, FUN = function(p) p.adjust(p, "BH")))
  }
})

test_that("plot symbols respect the selected p-value and strict cutoff", {
  df_Test <- MultipleTestingFixture()
  vars_x <- paste0("x", 1:6)
  comparison <- PlotPValueComparisons(df_Test, "g", vars_x, PVar = "PValueFDR")
  expect_true(all(comparison$data$Sig == "ns"))
  expect_equal(comparison$data$logp, -log10(comparison$data$p.adj))
  anova <- PlotAnovaRelationshipsMatrix(df_Test, "g", vars_x, Pthresh = .01)
  expect_true(all(anova$Results$p.signif == "ns"))
  adjusted <- PlotAnovaRelationshipsMatrix(df_Test, "g", vars_x[1:4],
    covariates = "x5", PVar = "PValueFDR")
  df_Anova <- adjusted$Unadjusted$PvalTable
  expect_equal(nrow(df_Anova), 4L)
  expect_equal(df_Anova$p.adj, p.adjust(df_Anova$p, "BH"))
  expect_equal(adjusted$Results$PValueFDR, df_Anova$p.adj)
  expect_equal(length(df_Anova$PlotText), 4L)
  mining <- PlotPairwiseMiningMatrix(df_Test, "g", vars_x, "0", Pthresh = .25)
  expect_equal(nzchar(mining$Results$SignificanceLabel), mining$Results$Significant)
  expect_equal(ScidrPValueStars(c(.049, .05, NA), Pthresh = .05), c("*", "ns", NA))

  df_Test$z <- rnorm(100)
  df_Test$m <- rnorm(100)
  residual <- residuals(lm(x1 ~ z * m, data = df_Test))
  product <- residuals(lm(I(z * m) ~ z + m, data = df_Test))
  df_Test$i <- as.numeric(scale(residual)) + as.numeric(scale(product)) * qt(.99, 96) / sqrt(96)
  fit <- suppressMessages(PlotInteractionEffectsMatrix(df_Test, mode = "coefficients", predictor_vars = "z", outcome_vars = "i", interVar = "m", Pthresh = .01))
  expect_equal(fit$Results$PValue, .02)
  expect_equal(as.character(fit$p$data$sig), "ns ")
  expect_equal(as.character(fit$p_FDR$data$sig_FDR), "ns ")
})

test_that("feature adjustments preserve BH and method-specific values", {
  df_Test <- MultipleTestingFixture()
  df_R <- MakeUnivariateRegressionTable(df_Test, "y", paste0("x", 1:6),
    Standardization = "predictor", standardization_sample = "model_complete",
    fdr_scope = "per_outcome")$Results
  expect_equal(df_R$PValueFDR, p.adjust(df_R$PValue, "BH"))
  expect_equal(df_R$N, vapply(df_Test[paste0("x", 1:6)], function(x) sum(complete.cases(x, df_Test$y)), integer(1)), ignore_attr = TRUE)
  ora <- FeatureSet_AnalyzeORA(list(A = letters[1:4], B = letters[4:10]), letters[1:2],
    letters, method = "none", cutoff = .025)
  expect_equal(ora$Results$FDR, p.adjust(ora$Results$PValue, "BH"))
  expect_equal(ora$Results$GlobalFDR, ora$Results$FDR)
  expect_equal(ora$Results$AdjustedPValue, ora$Results$PValue)
  expect_equal(nrow(ora$Significant), 1L)
})
