test_that("codebook updates preserve metadata and only replace attached labels", {
  df_Data <- data.frame(x = 1:5, y = 1:5, z = 1:5)
  attr(df_Data$x, "label") <- "Age"
  df_Book <- data.frame(Variable = c("x", "y", "w"), Label = c("Old", "Height", "Unused"),
                        Category = "Clinical", Notes = 1:3)
  updated <- Codebook_Update(df_Data, df_Book, RemoveMissing = FALSE, ReplaceLabels = TRUE)
  expect_equal(updated$UpdatedCodebook$Label, c("Age", "Height", "Unused", "z"))
  expect_equal(updated$UpdatedCodebook$Notes[1:3], 1:3)
  expect_equal(updated$MismatchedLabels$Variable, "x")
  expect_equal(updated$NewVariables, "z")
  expect_equal(updated$NotExistingVariables, "w")
  expect_equal(Codebook_Update(df_Data, df_Book["Variable"])$UpdatedCodebook$Variable, names(df_Data))
  expect_error(Codebook_Update(df_Data, df_Book[c(1, 1), ]), "unique")
})

test_that("interaction tiles report signed coefficients or the joint test", {
  set.seed(31)
  df_Data <- data.frame(x = rnorm(150), z = rnorm(150), g = factor(rep(1:3, 50)))
  df_Data$y <- with(df_Data, -4 * x * z + rnorm(150))
  fit <- PlotInteractionEffectsMatrix(df_Data, mode = "coefficients", predictor_vars = "x", outcome_vars = "y", interVar = "z")
  expect_equal(unname(fit$C[1, 1]), unname(coef(lm(y ~ x * z, df_Data))[4]))
  expect_equal(as.character(fit$p$data$sig), "- ***")
  df_Data$y <- with(df_Data, as.numeric(g) * x + rnorm(150))
  fit <- PlotInteractionEffectsMatrix(df_Data, mode = "coefficients", predictor_vars = "x", outcome_vars = "y", interVar = "g")
  joint <- anova(lm(y ~ x + g, df_Data), lm(y ~ x * g, df_Data))
  expect_equal(fit$Results$PValue, joint[2, "Pr(>F)"])
  expect_true(is.na(fit$C[1, 1]))
  expect_equal(nrow(fit$Coefficients), 2)
  expect_match(as.character(fit$p$data$sig_FDR), "Joint")
  df_Data$x <- 1
  expect_warning(failed <- PlotInteractionEffectsMatrix(df_Data, mode = "coefficients", predictor_vars = "x", outcome_vars = "y", interVar = "g"), "Rank-deficient")
  expect_true(is.na(failed$pvals[1, 1]))
})

test_that("identical display labels retain separate p-value rows", {
  df_Data <- data.frame(g = factor(rep(1:2, each = 30)), x = 1:60, y = 2:61)
  attr(df_Data$x, "label") <- attr(df_Data$y, "label") <- "Score"
  p <- PlotPValueComparisons(df_Data, "g", c("x", "y"))
  built <- ggplot2::ggplot_build(p)
  expect_equal(as.character(built$layout$panel_params[[1]]$y$get_labels()), rep("Score", 2))
  expect_equal(built$data[[2]]$label, rep("Score", 2))
})

test_that("interaction plots and results use the same BH family and cutoff", {
  set.seed(47)
  df_Data <- data.frame(x = rnorm(120), z = rnorm(120), g = factor(rep(1:2, 60)),
                        a = rnorm(120), b = rnorm(120))
  df_Data$a <- with(df_Data, a - 0.6 * x * (g == "2"))
  attr(df_Data$x, "label") <- "Age"
  fit <- PlotInteractionEffectsMatrix(df_Data, mode = "coefficients", predictor_vars = c("x", "z"), outcome_vars = c("a", "b"),
    interVar = "g", PVar = "PValueFDR", Pthresh = 0.1, fdr_scope = "per_predictor")
  expected <- coef(lm(a ~ x * g, df_Data))[4]
  expect_equal(unname(fit$C[1, 1]), unname(expected))
  expect_equal(rownames(fit$C), c("Age", "z"))
  expect_equal(fit$p$data$sig, fit$p_FDR$data$sig_FDR)
  expect_equal(fit$p$data$P_Selected, fit$Results$PValueFDR)
  expect_equal(fit$p$data$sig != "ns ", fit$Results$Significant)
  expect_equal(fit$p$data$P_FDR[1:2], p.adjust(fit$p$data$P[1:2], "BH"))
})

test_that("invalid interaction requests remain visible without a test", {
  df_Data <- data.frame(x = 1:20, g = factor(rep(1:2, 10)), f = factor(rep(1:4, 5)))
  expect_warning(
    fit <- PlotInteractionEffectsMatrix(df_Data, mode = "coefficients", predictor_vars = "x", outcome_vars = c("x", "f"), interVar = "g"),
    "numeric outcome"
  )
  expect_equal(fit$Results$Status, rep("failed", 2))
  expect_true(all(is.na(fit$pvals)))
  expect_equal(fit$p$data$sig, rep("na", 2))
})

test_that("coefficient plots and results use the same strict cutoff", {
  set.seed(204)
  df_Test <- data.frame(x = rnorm(60), y = rnorm(60), z = rnorm(60))
  attr(df_Test$x, "label") <- "Age"
  fit <- PlotInteractionEffectsMatrix(df_Test, interVar = "z", predictor_vars = "x",
    outcome_vars = "y", mode = "coefficients")
  boundary <- PlotInteractionEffectsMatrix(df_Test, interVar = "z", predictor_vars = "x",
    outcome_vars = "y", mode = "coefficients", Pthresh = fit$Results$PValue, Relabel = FALSE)
  expect_false(boundary$Results$Significant)
  expect_identical(as.character(boundary$p$data$sig), "ns ")
  expect_identical(rownames(boundary$C), "x")
  expect_error(PlotInteractionEffectsMatrix(df_Test, "z", "y", "x",
    mode = "coefficients", covariate_interactions = TRUE), "slope mode")
})
