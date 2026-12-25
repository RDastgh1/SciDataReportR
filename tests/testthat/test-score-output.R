test_that("score names preserve inputs, reserved suffixes and row counts", {
  df_Test <- data.frame(x = 1:4, x_2 = 5:8)
  expect_identical(.ResolveScoreNames(c("x", "x_3"), names(df_Test)), c("x_4", "x_3"))
  expect_error(.ScoreOutput(df_Test, df_Test, NA), "TRUE or FALSE")
  expect_error(.ScoreOutput(df_Test, df_Test[1:2, ], TRUE), "one row")
  expect_identical(.ScoreOutput(df_Test, df_Test[FALSE], TRUE)$CombinedData, df_Test)
})

test_that("PCA fits and projections preserve input data and fitted score names", {
  df_Test <- iris
  df_Test$Sepal.Length[2] <- NA
  df_Test$PC1 <- df_Test$RC1 <- seq_len(nrow(df_Test))
  vars_x <- names(iris)[1:4]
  Fit <- function(keep, strategy = "complete_cases") PCA_CreateObject(df_Test, vars_x,
    Mode = "omics", backend = "prcomp", rotate = "none", n_components = 2,
    MissingDataStrategy = strategy, ImputeMethod = "median", MaxMissingForImputation = .5,
    suppress_warnings = TRUE, ReturnCombinedData = keep)
  fit <- Fit(TRUE)
  compact <- Fit(FALSE)
  expect_identical(fit$CombinedData[names(df_Test)], df_Test)
  expect_true(all(is.na(fit$Scores[2, ])))
  expect_identical(names(fit$Scores), fit$ScoreNames)
  expect_match(fit$ScoreNames[1], "_2$")
  expect_true(all(fit$ScoreNames %in% names(fit$LoadingTable)))
  expect_equal(fit$Scores, compact$Scores)
  expect_null(compact$CombinedData)
  expect_error(PCA_Plot(compact, Var = "Species"), "ReturnCombinedData")
  expect_no_error(PCA_Plot(compact, Mode = "2D", component_indices = 1:2))
  imputed <- Fit(TRUE, "impute")
  expect_true(is.na(imputed$CombinedData$Sepal.Length[2]))
  expect_true(all(is.finite(as.matrix(imputed$Scores[2, ]))))
  projected <- PCA_Project(iris, PCAInput = compact, ReturnCombinedData = FALSE)
  expect_identical(projected$ScoreNames, fit$ScoreNames)
  expect_null(projected$CombinedData)
  df_New <- iris
  df_New[[fit$ScoreNames[1]]] <- 0
  again <- PCA_Project(df_New, PCAInput = fit)
  expect_identical(again$CombinedData[names(df_New)], df_New)
  expect_equal(unname(as.matrix(again$Scores)), unname(as.matrix(projected$Scores)))
})

test_that("MCA coordinates keep their structure with optional combined data", {
  skip_if_not_installed("FactoMineR")
  df_Test <- data.frame(a = factor(rep(1:3, 10)), b = factor(rep(1:2, 15)),
    c = factor(rep(1:5, 6)))
  single <- MCA_CreateObject(df_Test, names(df_Test), n_components = 1)
  expect_identical(single$ScoreNames, "Dim 1")
  expect_identical(names(single$LoadingTable), single$ScoreNames)
  expect_equal(single$CombinedData[[single$ScoreNames]], unname(single$Scores$coord[, 1]))
  fit <- MCA_CreateObject(df_Test, names(df_Test), n_components = 2)
  df_Test[[fit$ScoreNames[1]]] <- 1
  compact <- MCA_CreateObject(df_Test, c("a","b","c"), n_components = 2, ReturnCombinedData = FALSE)
  expect_identical(compact$ScoreNames, colnames(compact$Scores$coord))
  expect_match(compact$ScoreNames[1], "_2$")
  expect_null(compact$CombinedData)
})

test_that("feature sets keep one ID and remap metadata on projection", {
  df_Test <- transform(iris, id = seq_len(nrow(iris)), A_mean_z = 0)
  sets <- list(A = names(iris)[1:2], B = names(iris)[3:4])
  fit <- FeatureSet_CreateScoreObject(df_Test, sets, id_var = "id", methods = c("mean_z", "pca"), batch_size = 1)
  expect_identical(fit$ScoreNames[1], "A_mean_z_2")
  expect_identical(names(fit$CombinedData), c(names(df_Test), fit$ScoreNames))
  df_New <- transform(df_Test, A_mean_z_2 = 1)
  projected <- FeatureSet_ProjectScores(fit, df_New, ReturnCombinedData = FALSE)
  expect_null(projected$CombinedData)
  expect_identical(projected$ScoreNames, projected$Codebook$Variable)
  expect_identical(names(projected$Scores), c("id", projected$ScoreNames))
  expect_identical(unique(projected$ParticipantCoverage$Variable), projected$ScoreNames)
  expect_identical(fit$ScoreNames[1], "A_mean_z_2")
  expect_equal(unname(as.matrix(projected$Scores)), unname(as.matrix(fit$Scores)))
})

test_that("embedding scores work without combined data and retain names", {
  skip_if_not_installed("uwot")
  skip_if_not_installed("Rtsne")
  set.seed(77)
  df_Test <- data.frame(matrix(rnorm(200), 40), UMAP1 = 0, TSNE1 = 0)
  vars_x <- names(df_Test)[1:5]
  df_Test[1, 1] <- NA
  u <- UMAP_CreateObject(df_Test, vars_x, ReturnCombinedData = FALSE)
  t_fit <- TSNE_CreateObject(df_Test, vars_x, ReturnCombinedData = FALSE)
  for (fit in list(u, t_fit)) {
    expect_null(fit$CombinedData)
    expect_true(all(is.na(fit$Scores[1, ])))
    expect_match(fit$ScoreNames[1], "_2$")
    expect_error(PlotEmbedding(fit, "UMAP1"), "ReturnCombinedData")
    expect_s3_class(PlotEmbedding(fit), "ggplot")
  }
  expect_identical(UMAP_Project(df_Test[vars_x], u)$ScoreNames, u$ScoreNames)
})
