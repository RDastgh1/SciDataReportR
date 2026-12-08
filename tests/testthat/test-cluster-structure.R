StructureVars <- paste0("Var", 1:4)

test_that("no-shift split shows no meaningful structure difference", {
  df_Train <- EmbeddedTestData("Training", StructureVars)
  idx <- seq_len(nrow(df_Train)) %% 2 == 0
  res <- suppressMessages(CompareClusterStructure(df_Train[idx, ], df_Train[!idx, ],
    variables = StructureVars, n_perm = 199, n_splits = 50, seed = 1L))
  expect_s3_class(res, "ClusterStructureComparison")
  expect_equal(nrow(res$edges), choose(length(StructureVars), 2))
  expect_equal(sum(res$edges$Meaningful), 0)
  expect_lte(res$global$Statistic[1], res$no_shift$delta * 1.5)
})

test_that("a planted change in marker relationships is detected", {
  df_A <- EmbeddedTestData("Training", StructureVars)
  df_B <- EmbeddedTestData("Projection", StructureVars)
  df_B$Var3 <- -df_B$Var3
  res <- suppressMessages(CompareClusterStructure(df_A, df_B, variables = StructureVars,
    n_perm = 499, n_splits = 50, seed = 2L))
  expect_lt(res$global$P[1], 0.01)
  flagged <- res$edges[res$edges$Meaningful, ]
  expect_true(all(flagged$Var1 == "Var3" | flagged$Var2 == "Var3"))
  expect_gt(nrow(flagged), 0)
  expect_s3_class(plot(res), "ggplot")
  expect_output(print(res), "Cluster structure comparison")
})

test_that("structure comparison ignores shifts and rescaling", {
  df_A <- EmbeddedTestData("Training", StructureVars)
  df_B <- EmbeddedTestData("Projection", StructureVars)
  df_B2 <- df_B; df_B2[] <- lapply(df_B, function(x) 3 * x + 10)
  r1 <- suppressMessages(CompareClusterStructure(df_A, df_B, variables = StructureVars, n_perm = 99, n_splits = 20, seed = 3L))
  r2 <- suppressMessages(CompareClusterStructure(df_A, df_B2, variables = StructureVars, n_perm = 99, n_splits = 20, seed = 3L))
  expect_equal(r1$edges, r2$edges)
  expect_equal(r1$global, r2$global)
})

test_that("too few permutations triggers the Holm floor message", {
  df_A <- EmbeddedTestData("Training", StructureVars)
  df_B <- EmbeddedTestData("Projection", StructureVars)
  expect_message(CompareClusterStructure(df_A, df_B, variables = StructureVars, n_perm = 19, n_splits = 10),
                 "smallest Holm-adjusted edge P")
})

test_that("finalize stores a structure reference and projection reports it", {
  model <- ProjectionTestModel()
  ref <- model$ModelInfo_SOM$ProjectionReference$structure
  expect_false(is.null(ref))
  expect_equal(ref$variables, model$vars_used)
  expect_true(is.finite(ref$no_shift$delta))

  df_New <- EmbeddedTestData("Projection")
  proj <- suppressWarnings(suppressMessages(ProjectCluster(model, df_New, structure_n_perm = 199)))
  expect_s3_class(proj$ProjectionFit$structure, "ClusterStructureComparison")
  row <- proj$ProjectionFit$cohort_shift[proj$ProjectionFit$cohort_shift$Test == "Marker structure", ]
  expect_equal(nrow(row), 1L)
  expect_true(is.finite(row$EffectSize))
  # Same column names as CompareClusterStructure(), labels attached, plot builds
  expect_true(all(c("P_Holm", "Meaningful") %in% names(proj$ProjectionFit$structure$edges)))
  expect_equal(names(proj$ProjectionFit$structure$variable_labels), model$vars_used)
  expect_s3_class(ggplot2::ggplot_build(plot(proj$ProjectionFit$structure)), "ggplot_built")

  off <- suppressWarnings(suppressMessages(ProjectCluster(model, df_New, structure_test = FALSE)))
  expect_null(off$ProjectionFit$structure)
  expect_false("Marker structure" %in% off$ProjectionFit$cohort_shift$Test)

  legacy <- model
  legacy$ModelInfo_SOM$ProjectionReference$structure <- NULL
  expect_message(suppressWarnings(ProjectCluster(legacy, df_New, structure_n_perm = 99)),
                 "no stored structure reference")
})

test_that("complete-data Spearman fast path matches pairwise cor()", {
  set.seed(11)
  X <- matrix(rnorm(400 * 5), 400, dimnames = list(NULL, paste0("V", 1:5)))
  X[, 2] <- round(X[, 2], 1)  # ties
  net <- .StructureNet(X, "spearman")
  ref <- suppressWarnings(stats::cor(X, method = "spearman", use = "pairwise.complete.obs"))
  expect_equal(net$cor, ref)
  # Missing values still take the pairwise path
  X[c(3, 50), 4] <- NA
  expect_equal(.StructureNet(X, "spearman")$cor,
               suppressWarnings(stats::cor(X, method = "spearman", use = "pairwise.complete.obs")))
})
