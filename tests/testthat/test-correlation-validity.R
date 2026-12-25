CorrelationAuditData <- function() {
  set.seed(42)
  df_Test <- data.frame(x = rnorm(36), y = rnorm(36), z = rnorm(36), w = rnorm(36),
                        g = factor(rep(c("A", "B"), each = 18)))
  df_Test$y <- df_Test$y + .4 * df_Test$x + .8 * df_Test$z
  df_Test$x[2] <- NA
  df_Test$w[6:9] <- NA
  df_Test
}

test_that("small raw and adjusted p-values do not display as zero", {
  df_Test <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
  correlations <- PlotCorrelationsHeatmap(df_Test, "tau", "p_tau")
  expect_true(correlations$Results$PValue > 0 && correlations$Results$PValue < 1e-5)
  plots <- PlotSigCorrelations(df_Test, correlations, group_var = "Diagnosis")
  subtitle <- paste(deparse(plots[[1]]$labels$subtitle, width.cutoff = 500L), collapse = " ")
  expect_match(subtitle, 'italic("p") < "0.00001"', fixed = TRUE)
  expect_match(subtitle, 'italic("p_FDR") < "0.00001"', fixed = TRUE)
})

test_that("partial inference is scale invariant and scatterplots reproduce the analysis", {
  df_Test <- CorrelationAuditData()
  a <- PlotCorrelationsHeatmap(df_Test, "x", "y", c("z","w"), Pthresh = .01)
  df_Complete <- na.omit(df_Test)
  expect_equal(a$Results$PValue, summary(lm(y ~ x + z + w, df_Complete))$coef[2,4])
  expect_equal(a$Results$stars, "")
  expect_false(a$Results$Significant)
  expect_equal(a$Results$CovariateDf, 2)
  expect_equal(c(a$Results$ConfLow, a$Results$ConfHigh),
               tanh(atanh(a$Results$Estimate) + c(-1,1) * qnorm(.975) / sqrt(26)))
  b <- PlotSigCorrelations(df_Test, a, group_var = "g")
  expect_equal(nrow(b[[1]]$data), 31)
  expect_equal(with(b[[1]]$data, cor(x,y)), a$Results$Estimate)
  df_Test$z <- df_Test$z * 1e-7
  df_Test$y <- df_Test$y * 1e-8
  scaled <- PlotCorrelationsHeatmap(df_Test, "x", "y", c("z","w"))
  expect_equal(scaled$Results$Estimate, a$Results$Estimate)
  expect_equal(scaled$Results$PValue, a$Results$PValue)
})

test_that("partial rank inference accounts for the fitted design", {
  df_Test <- CorrelationAuditData()
  df_Test$x <- round(df_Test$x)
  df_Complete <- na.omit(df_Test)
  a <- PlotCorrelationsHeatmap(df_Test, "x", "y", c("z","w"), method = "spearman")
  fit <- lm(rank(y) ~ rank(x) + rank(z) + rank(w), data = df_Complete)
  expect_equal(a$Results$PValue, summary(fit)$coef[2,4])
  expect_warning(k <- PlotCorrelationsHeatmap(df_Test, "x", "y", "z", method = "kendall"), "Kendall")
  expect_equal(k$Results$Status, "failed")
  expect_true(is.na(k$Unadjusted$p[1,1]))
})

test_that("self comparisons, mirrors and failed adjustments cannot inflate the BH family", {
  df_Test <- CorrelationAuditData()
  a <- PlotCorrelationsHeatmap(df_Test, c("x","y","z"), c("z","y"))
  expect_true(is.na(a$Unadjusted$p["y","y"]))
  expect_true(is.na(a$Unadjusted$p["z","z"]))
  expected <- p.adjust(c(a$Unadjusted$p["x",], a$Unadjusted$p["y","z"]), "BH")
  expect_equal(unname(a$FDRCorrected$p["y","z"]), unname(expected[3]))
  expect_equal(a$FDRCorrected$p["y","z"], a$FDRCorrected$p["z","y"])
  expect_length(PlotSigCorrelations(df_Test, a, group_var = "g"), 1)
  df_Test$x[19:36] <- NA
  expect_warning(b <- PlotCorrelationsHeatmap(df_Test, c("x","z"), "y", "g"), "adjustment")
  expect_true(is.na(b$Unadjusted$r["x","y"]))
  expect_equal(b$FDRCorrected$p["z","y"], b$Unadjusted$p["z","y"])
  expect_equal(b$Diagnostics$Status, c("failed","ok"))
})

test_that("unavailable split correlations and boundary tests stay unavailable", {
  df_Test <- CorrelationAuditData()
  df_Test$cov <- ifelse(df_Test$g == "A", 1, df_Test$w)
  split <- suppressWarnings(PlotSplitCorrelationHeatmap(df_Test,"z","y","g",covariates = "cov"))
  expect_true(is.na(split$Unadjusted$p$A[1,1]))
  expect_true(is.finite(split$Unadjusted$p$B[1,1]))
  cmp <- suppressWarnings(PlotCorrelationComparisons(df_Test,"z","y","g",covariates = "cov"))
  expect_false(cmp$Results$TestAvailable)
  expect_equal(cmp$Results$Status, "failed")
  expect_true(is.na(cmp$Unadjusted$p[1,1]))
  df_Test$y[1:18] <- df_Test$z[1:18]
  boundary <- suppressWarnings(PlotCorrelationComparisons(df_Test,"z","y","g"))
  expect_false(boundary$Results$TestAvailable)
  expect_true(is.finite(boundary$Results$DeltaR))
  expect_true(is.na(boundary$Results$FisherZ))
})

test_that("a sparse point-biserial pair does not abort valid pairs", {
  df_Test <- CorrelationAuditData()
  df_Test$sparse <- NA_real_
  df_Test$sparse[c(1,20)] <- 1:2
  expect_warning(a <- PlotPointCorrelationsHeatmap(df_Test, "g", c("sparse","y")), "Too few")
  expect_equal(a$Results$Status, c("failed","ok"))
  expect_equal(a$Results$N, c(2,36))
  expect_equal(a$Results$PValue[2], cor.test(df_Test$y, as.numeric(df_Test$g))$p.value)
})
