test_that("repeated codebook labels retain distinct feature distributions", {
  df_Test <- data.frame(g = rep(c("A", "B"), each = 5), x = 1:10, y = 101:110)
  df_Book <- data.frame(Variable = c("x", "y"), Label = "Concentration")
  expect_warning(p <- PlotFeatureGroupComparisons(df_Test, c("x", "y"), "g", df_Book), "x, y")
  built <- ggplot2::ggplot_build(p)
  expect_equal(nrow(built$layout$layout), 2)
  expect_equal(sort(built$data[[1]]$middle), c(3, 8, 103, 108))
  expect_equal(as.integer(table(built$data[[2]]$PANEL, built$data[[2]]$group)), rep(5L, 4))
  expect_equal(unique(p$data$Label), "Concentration")
  expect_no_error(ggplot2::ggplotGrob(p))
})

test_that("Cramer's V uses the same Pearson magnitude independently of the test", {
  df_Test <- data.frame(
    g = factor(rep(c("A", "B"), each = 10), levels = c("A", "B", "C")),
    f = factor(rep(c("No", "Yes", "No", "Yes"), c(8, 2, 2, 8))))
  tab <- table(droplevels(df_Test$g), df_Test$f)
  comparison <- MakeComparisonTable(df_Test, "g", "f")
  pair <- PlotPairwiseMiningMatrix(df_Test, "g", "f", "A")
  chi <- PlotChiSqCovar(df_Test, "g", "f")
  expect_equal(comparison$Results$effect_size, 0.6)
  expect_true(is.na(comparison$Results$signed_effect_size))
  expect_equal(pair$Results$CramersV, 0.6)
  expect_equal(pair$Results$EffectMagnitude, 0.6)
  expect_equal(chi$p$data$cramers_v, 0.6)
  expect_equal(pair$Results$PValue, stats::chisq.test(tab)$p.value)
  expect_equal(chi$p$data$pval, stats::chisq.test(tab)$p.value)
  expect_equal(comparison$Results$PValue, stats::chisq.test(tab, correct = FALSE)$p.value)
  expect_equal(.CramersV(table(df_Test$g, df_Test$f)), 0.6)
  expect_equal(.CramersV(matrix(10, 2, 2)), 0)
  expect_true(is.na(.CramersV(matrix(c(0, 5, 0, 5), 2))))
  expect_true(is.na(.CramersV(matrix(0, 3, 3))))
  set.seed(332)
  for (i in 1:50) {
    counts <- matrix(sample(6:100, 12, replace = TRUE), 3, 4)
    expected <- sqrt(unname(stats::chisq.test(counts, correct = FALSE)$statistic) / (2 * sum(counts)))
    expect_equal(.CramersV(counts), expected)
    expect_equal(.CramersV(t(counts)), expected)
  }
})

test_that("Hochberg on unique pairs matches p.adjust and excludes the diagonal", {
  p <- c(0.06, 0.11, 0.19)
  pm <- matrix(0, 3, 3)
  pm[upper.tri(pm)] <- p
  pm <- pm + t(pm)
  adjusted <- ApplyFDRCorrection(pm, method = "hochberg")
  expect_equal(adjusted[upper.tri(pm)], stats::p.adjust(p, "hochberg"))
  expect_equal(adjusted[upper.tri(pm)], c(0.18, 0.19, 0.19))
  expect_equal(adjusted, t(adjusted))
  expect_true(all(is.na(diag(adjusted))))
  diag(pm) <- NA_real_
  whole <- ApplyFDRCorrection(pm, method = "hochberg", symmetric = FALSE)
  expect_equal(whole[upper.tri(pm)], rep(0.19, 3))
  expect_equal(ApplyFDRCorrection(pm), ApplyFDRCorrection(pm, symmetric = FALSE))
})

test_that("score objects keep original values, resolved names and legacy accessors", {
  df_Test <- data.frame(x = c(1:5, NA), Z_x = 11:16, Z_x_2 = 21:26, M_x = 31:36)
  attr(df_Test$x, "label") <- "Marker"
  z <- ZScore_CreateObject(df_Test, "x")
  m <- MScore_CreateObject(df_Test, "x")
  expect_identical(z$ScoreNames, "Z_x_3")
  expect_identical(m$ScoreNames, "M_x_2")
  expect_identical(z$Scores, z$ZScores)
  expect_identical(m$Scores, m$MScores)
  expect_identical(z$CombinedData, z$DataWithZ)
  expect_identical(m$CombinedData, m$DataWithM)
  for (fit in list(z, m)) {
    expect_identical(fit$CombinedData[names(df_Test)], df_Test)
    expect_identical(fit$CombinedData[fit$ScoreNames], fit$Scores)
    expect_true(is.na(fit$Scores[[1]][6]))
  }
  expect_equal(as.numeric(z$Scores[[1]]), as.numeric(scale(df_Test$x)))
  expect_equal(as.numeric(m$Scores[[1]]), (c(1:5, NA) - 3) / 1.4826)
  if (requireNamespace("Hmisc", quietly = TRUE)) expect_equal(attr(z$Scores[[1]], "label"), "Z_Marker")
  compact <- MScore_CreateObject(df_Test, "x", ReturnCombinedData = FALSE)
  expect_null(compact$CombinedData)
  expect_null(compact$DataWithM)
  expect_identical(m$Scores, compact$Scores)
  expect_error(ZScore_CreateObject(df_Test, "x", ReturnCombinedData = NA), "TRUE or FALSE")
})

test_that("projection keeps fitted names by variable and protects new columns", {
  df_Train <- data.frame(x = 1:6, y = 6:1, Ref_x = 11:16)
  z <- ZScore_CreateObject(df_Train, c("x", "y"), names_prefix = "Ref_", ReturnCombinedData = FALSE)
  expect_null(z$DataWithZ)
  expect_null(z$CombinedData)
  df_New <- df_Train[c(3, 2, 6), c("x", "y")]
  Project <- function(...) ZScore_Project(df_New, c("y", "x"), parameters = z,
    ParameterInputType = "ZScoreObj", ...)
  projected <- Project()
  expect_identical(projected$ScoreNames, c("Ref_y", "Ref_x_2"))
  expect_equal(projected$Scores$Ref_x_2, z$Scores$Ref_x_2[c(3, 2, 6)])
  expect_identical(Project(names_prefix = "Visit_")$ScoreNames, c("Visit_y", "Visit_x"))
  expect_identical(ZScore_Project(df_New, parameters = z$Parameters)$ScoreNames, z$ScoreNames)
  df_New$Ref_x_2 <- 100
  again <- Project()
  expect_identical(again$CombinedData[names(df_New)], df_New)
  expect_identical(again$ScoreNames, c("Ref_y", "Ref_x_2_2"))
  expect_equal(again$Scores[[2]], projected$Scores[[2]])
  expect_null(Project(ReturnCombinedData = FALSE)$DataWithZ)
  model <- list(vars_used = c("x", "y"), ZScoreObject = z, ZScoreVars = z$ScoreNames)
  df_Model <- .SOMProjectedZScores(model, df_New)
  expect_identical(names(df_Model), z$ScoreNames)
  expect_equal(df_Model[[1]], projected$Scores[[2]])
})

test_that("spider charts use the calculated scores even with existing Z columns", {
  df_Test <- iris
  df_Test$Z_Sepal.Length <- 100
  p <- PlotSpiderChart(df_Test, names(iris)[1:4], group_var = "Species", ShowPoints = TRUE)
  points <- Filter(function(layer) inherits(layer$geom, "GeomPoint"), p$layers)
  df_Points <- points[[1]]$data
  actual <- df_Points$Value[df_Points$Variable == "Sepal.Length"]
  expected <- tapply(as.numeric(scale(iris$Sepal.Length)), iris$Species, mean)
  expect_equal(sort(actual), sort(as.numeric(expected)))
})

test_that("existing score columns in a new cohort do not change SOM assignments", {
  skip_if_not_installed("kohonen")
  skip_if_not_installed("aweSOM")
  df_Train <- iris[, 1:4]
  vars_Train <- names(df_Train)
  df_Train$Z_Sepal.Length <- 42
  fit <- suppressWarnings(CreateClusterModel_SOM_KMeans(df_Train, vars_Train,
    method = "finalize", final_k = 3, som_xdim = 3, som_ydim = 3,
    som_epochs = 10L, seed = 102L, Relabel = FALSE))
  df_New <- iris[c(5, 40, 75, 130), 1:4]
  clean <- suppressMessages(suppressWarnings(Cluster_Project(fit, df_New)))
  df_New$Z_Sepal.Length_2 <- -99
  df_New$Z_Sepal.Width <- 101
  extra <- suppressMessages(suppressWarnings(Cluster_Project(fit, df_New)))
  expect_identical(extra$DataWithClusters$SOM_Node, clean$DataWithClusters$SOM_Node)
  expect_identical(extra$DataWithClusters$Cluster, clean$DataWithClusters$Cluster)
  expect_identical(extra$DataWithClusters$Z_Sepal.Width, df_New$Z_Sepal.Width)
})
