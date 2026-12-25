test_that("batched fits preserve scores and projection", {
  sets <- list(a = names(iris)[1:2], b = names(iris)[2:4])
  Fit <- function(n) FeatureSet_CreateScoreObject(iris, sets, methods = c("mean_z","pca"), batch_size = n)
  expect_equal(Fit(1)$Scores, Fit(NULL)$Scores)
  expect_equal(FeatureSet_ProjectScores(Fit(1),iris)$Scores, Fit(NULL)$Scores)
  expect_error(Fit(0),"batch_size")
})
test_that("feature regression matches independent models and evidence retains labels", {
  x <- iris[1:2]
  x[2,1] <- NA
  fit <- MakeUnivariateRegressionTable(
    data.frame(x, response = iris$Petal.Width), "response", names(x),
    Standardization = "predictor", standardization_sample = "model_complete",
    fdr_scope = "per_outcome")$Results
  expect_equal(fit$Estimate[1],unname(coef(lm(iris$Petal.Width[-2] ~ scale(x[-2,1])))[2]))
  expect_equal(fit$N,c(149,150))
  e <- PlotFeatureEvidence(data.frame(a="a",b="b",c="c"),"a","b","c",variables=c("a","d"))
  expect_equal(e$Unmatched,"d")
})
