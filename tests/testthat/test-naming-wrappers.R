test_that("standardization compatibility wrappers return identical objects", {
  df <- data.frame(a = c(1, 2, 3), b = c(4, 5, 6))

  expect_warning(legacy <- CalcZScore(df, variables = c("a", "b"), RetainLabels = FALSE), "deprecated")
  expect_identical(
    legacy,
    ZScore_CreateObject(df, variables = c("a", "b"), RetainLabels = FALSE)
  )

  expect_warning(legacy <- CalcMScore(df, variables = c("a", "b"), RetainLabels = FALSE), "deprecated")
  expect_identical(
    legacy,
    MScore_CreateObject(df, variables = c("a", "b"), RetainLabels = FALSE)
  )
})

test_that("Project_ZScore remains a compatibility wrapper", {
  df <- data.frame(a = c(1, 2, 3), b = c(4, 5, 6))
  z_obj <- ZScore_CreateObject(df, variables = c("a", "b"), RetainLabels = FALSE)

  expect_warning(legacy <- Project_ZScore(df, parameters = z_obj, ParameterInputType = "ZScoreObj"), "deprecated")
  expect_identical(
    legacy,
    ZScore_Project(df, parameters = z_obj, ParameterInputType = "ZScoreObj")
  )
})

test_that("data dictionary compatibility wrapper returns identical output", {
  skip_if_not_installed("codebook")

  df <- data.frame(
    group = factor(c("A", "B", "A")),
    value = c(1, 2, 3)
  )

  expect_warning(legacy <- Make_DataDictionary(df), "deprecated")
  expect_identical(
    legacy,
    Codebook_MakeDictionary(df)
  )
})

test_that("plot compatibility wrappers return ggplot objects", {
  skip_if_not_installed("plotrix")
  skip_if_not_installed("rstatix")

  df <- data.frame(
    group = rep(c("A", "B"), each = 4),
    x = c(1, 2, 3, 4, 2, 3, 4, 5),
    y = c(2, 3, 4, 5, 3, 4, 5, 6)
  )

  expect_warning(legacy <- CreateZScorePlot(df, TargetVar = "group", variables = c("x", "y")), "deprecated")
  expect_s3_class(
    legacy,
    "ggplot"
  )
  expect_s3_class(
    PlotZScore(df, TargetVar = "group", variables = c("x", "y")),
    "ggplot"
  )
})

test_that("PlotSplitViolin builds with internal half-violin geom", {
  skip_if_not_installed("emmeans")

  df <- data.frame(
    group = rep(c("A", "B"), each = 20),
    value = c(seq(1, 20), seq(6, 25))
  )

  p <- PlotSplitViolin(df, value, group)

  expect_s3_class(p, "ggplot")
  expect_equal(
    unname(vapply(p$layers[1:2], function(layer) class(layer$geom)[1], character(1))),
    c("GeomSdrHalfViolin", "GeomSdrHalfViolin")
  )
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("PCA and MCA compatibility wrappers expose the same structures", {
  skip_if_not_installed("psych")
  skip_if_not_installed("xtable")
  skip_if_not_installed("FactoMineR")

  pca_df <- data.frame(
    a = c(1, 2, 3, 4, 5, 6),
    b = c(2, 5, 4, 6, 3, 7),
    c = c(6, 1, 4, 3, 2, 5)
  )

  expect_warning(pca_old <- CreatePCATable(pca_df, variables = c("a", "b", "c"), n_components = 2), "deprecated")
  pca_new <- PCA_CreateObject(pca_df, variables = c("a", "b", "c"), n_components = 2)

  expect_named(pca_old, names(pca_new))

  mca_df <- data.frame(
    a = factor(c("low", "low", "mid", "mid", "high", "high")),
    b = factor(c("yes", "no", "yes", "no", "yes", "no")),
    c = factor(c("x", "x", "y", "y", "z", "z"))
  )

  expect_warning(mca_old <- CreateMCATable(mca_df, variables = c("a", "b", "c"), n_components = 2), "deprecated")
  mca_new <- MCA_CreateObject(mca_df, variables = c("a", "b", "c"), n_components = 2)

  expect_named(mca_old, names(mca_new))
})
