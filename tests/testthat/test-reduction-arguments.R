test_that("legacy variable names warn and duplicated inputs are rejected", {
  vars_x <- names(iris)[1:4]
  for (fun in list(PCA_CreateObject, MCA_CreateObject, PEER_CreateObject,
                   UMAP_CreateObject, TSNE_CreateObject, PCA_Project)) {
    expect_error(fun(iris, variables = vars_x, VarsToReduce = vars_x), "only one")
  }
  fit <- PCA_CreateObject(iris, variables = vars_x, n_components = 2)
  expect_warning(old <- PCA_CreateObject(iris, VarsToReduce = vars_x, n_components = 2),
                 "deprecated", class = "lifecycle_warning_deprecated")
  expect_equal(old$Scores, fit$Scores)
  expect_warning(result <- PCA_CreateObject(iris, vars_x, backend = "prcomp"), "Classic PCA")
  expect_identical(result$Backend, "psych")
  expect_warning(MCA_CreateObject(iris, c("Species", "Sepal.Width"), scale = TRUE,
                                 n_components = 2), "deprecated")
})

test_that("truncated PCA uses total variance and preserves principal component order", {
  set.seed(272)
  df_Test <- as.data.frame(matrix(rnorm(600), nrow = 60))
  reference <- stats::prcomp(df_Test, scale. = TRUE)
  variance <- reference$sdev^2 / sum(reference$sdev^2)
  for (backend in c("prcomp", "irlba")) {
    if (backend == "irlba" && !requireNamespace("irlba", quietly = TRUE)) next
    fit <- PCA_CreateObject(df_Test, names(df_Test), Mode = "omics", backend = backend,
      maxScreeComponents = 3, variance_threshold = .4, rotate = "none")
    n <- min(3, which(cumsum(variance) >= .4)[1])
    expect_equal(ncol(fit$Scores), n)
    expect_equal(unname(fit$pcaresults$Vaccounted["Proportion Var", ]),
                 variance[seq_len(n)], tolerance = 1e-5)
    expect_equal(unname(abs(as.matrix(fit$Scores))),
                 unname(abs(reference$x[, seq_len(n), drop = FALSE])), tolerance = 1e-4)
    expect_lt(max(fit$p_scree$data[["Cumulative Var"]]), 1)
  }
})

test_that("MCA labels and categories follow the source variable for repeated levels", {
  skip_if_not_installed("FactoMineR")
  df_Test <- data.frame(a = factor(rep(1:3, 10)), b = factor(rep(1:2, 15)))
  df_Test$a[4] <- NA
  attr(df_Test$a, "label") <- "Activity"
  fit <- MCA_CreateObject(df_Test, c("a", "b"), n_components = 2,
    VariableCategories = c("Symptoms", "Visit"))
  expect_equal(as.matrix(fit$LoadingTable), fit$mcaresults$var$coord)
  points <- tail(fit$Lollipop$layers, 1)[[1]]$data
  expect_true(all(startsWith(points$Display[points$Category == "Symptoms"], "Activity")))
  expect_setequal(points$Category, c("Symptoms", "Visit"))
  expect_no_error(ggplot2::ggplot_build(fit$Lollipop))
})

test_that("a single PCA component is projected without rotation", {
  fit <- PCA_CreateObject(iris, names(iris)[1:4], Mode = "omics", backend = "prcomp",
    n_components = 1)
  expect_identical(fit$pcaresults$rotation, "none")
  expect_equal(ncol(fit$Scores), 1L)
  expect_equal(PCA_Project(iris, PCAInput = fit)$Scores, fit$Scores)
})
