test_that("mixture tables align information criteria without changing native ranking", {
  set.seed(71)
  X <- matrix(rnorm(180 * 3), 180, 3)
  X[91:180, ] <- X[91:180, ] + 3
  candidates <- lapply(2:3, function(k) SciDataReportR:::.MclustCandidate(X, k, 1L))
  table <- dplyr::bind_rows(lapply(candidates, `[[`, "row"))
  for (i in seq_along(candidates)) {
    backend <- candidates[[i]]$fit
    expect_equal(table$LogLik[i], backend$loglik)
    expect_equal(table$AIC[i], -2 * backend$loglik + 2 * backend$df)
    expect_equal(table$BIC[i], -backend$bic)
    expect_equal(table$ICL[i], -backend$icl)
    expect_gte(table$ICL[i], table$BIC[i] - 1e-8)
  }
  old <- table
  old$BIC <- -old$BIC
  old$ICL <- -old$ICL
  higher <- c("Entropy", "MinClusterN", "SizeBalance")
  before <- SciDataReportR:::.ClusterAHP(old,
    higher = c("BIC", "ICL", higher), lower = "MaxUncertainty")$fit_table
  after <- SciDataReportR:::.ClusterAHP(table,
    higher = higher, lower = c("BIC", "ICL", "MaxUncertainty"))$fit_table
  expect_equal(after$ahp_index, before$ahp_index)
  expect_identical(after$Recommended, before$Recommended)
  expect_identical(SciDataReportR:::.ClusterMetricDirection(c("AIC", "BIC", "ICL", "LogLik"), after),
    c("lower", "lower", "lower", "higher"))
  plot <- Cluster_PlotFitReview(after)
  expect_true("LogLik" %in% levels(plot$data$Metric))
  expect_s3_class(ggplot2::ggplotGrob(plot), "gtable")
})

test_that("weighted SOM criteria use weighted likelihood and classification entropy", {
  set.seed(72)
  X <- matrix(rnorm(90 * 3), 90, 3)
  X[46:90, ] <- X[46:90, ] + 4
  weights <- rep(1:3, length.out = 90)
  fit <- SciDataReportR:::.FitWeightedSOMMclust(X, weights, 2L, 3L,
    itmax = 1000L, tol = 1e-8, starts = 2L)
  table <- fit$fit_info
  expect_equal(table$LogLik, fit$loglik)
  expect_equal(table$AIC, -2 * fit$loglik + 2 * table$WeightedParameterCount)
  expect_equal(table$BIC, -2 * fit$loglik + log(sum(weights)) * table$WeightedParameterCount)
  expect_equal(table$ICL, table$BIC - 2 * sum(weights * log(apply(fit$z, 1, max))))
})
