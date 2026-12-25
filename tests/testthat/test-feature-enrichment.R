test_that("ORA uses all eligible sets and preserves families and exact intervals", {
  sets <- list(
    FeatureSets = list(a = letters[1:5], b = letters[7:11], c = letters[3:6], d = character()),
    Coverage = data.frame(FeatureSet = letters[1:4], Term = c("Shared", "Other", "Shared", "Missing"), Source = c("X", "X", "Y", "Y"))
  )
  obj <- FeatureSet_AnalyzeORA(sets, list(A = letters[1:4], B = character()), letters, exact = TRUE)
  a <- subset(obj$Results, Key == "a" & Group == "A")
  expected <- fisher.test(matrix(c(4, 0, 1, 21), 2), alternative = "greater")
  expect_equal(a$PValue, phyper(3, 5, 21, 4, lower.tail = FALSE))
  expect_equal(a$ConfLow, as.numeric(expected$conf.int[1]))
  expect_equal(a$FDR, 2 * a$PValue)
  expect_equal(nrow(obj$Failures), 3)
  expect_equal(obj$ExcludedSets$Key, "d")
  expect_equal(length(obj$Plots$Heatmap), 2)
  expect_error(FeatureSet_AnalyzeORA(sets, "unknown", letters), "outside")
  expect_equal(nrow(FeatureSet_AnalyzeORA(list(a = "z"), "a", letters, min_size = 2)$Results), 0)
})

test_that("ranked enrichment matches fgsea and retains RNG and assay background", {
  skip_if_not_installed("fgsea")
  skip_if_not_installed("BiocParallel")
  sets <- list(a = letters[1:10], b = letters[8:22])
  ranks <- stats::setNames(seq(-13, 12), letters)
  bp <- BiocParallel::SerialParam()
  set.seed(101)
  before <- .Random.seed
  obj <- FeatureSet_AnalyzeGSEA(sets, ranks, algorithm = "simple", seed = 7, n_perm = 500, BPPARAM = bp, sensitivity_size = 15)
  expect_identical(.Random.seed, before)
  ref <- withr::with_seed(7, fgsea::fgseaSimple(sets, sort(ranks, decreasing = TRUE), minSize = 10, maxSize = 500, nperm = 500, BPPARAM = bp))
  i <- match(obj$Results$Key, ref$pathway)
  expect_equal(obj$Results$NES, ref$NES[i])
  expect_equal(obj$Results$PValue, ref$pval[i])
  expect_equal(obj$Results$LeadingEdge, ref$leadingEdge[i])
  expect_equal(length(obj$Ranking), 26)
  expect_equal(obj$Sensitivity$Key, "b")
  alternate <- FeatureSet_AnalyzeGSEA(sets, ranks, algorithm = "simple", seed = 7,
    n_perm = 500, BPPARAM = bp, sensitivity_size = 15, method = "none")
  expect_equal(alternate$Results$FDR, p.adjust(alternate$Results$PValue, "BH"))
  expect_equal(alternate$Results$AdjustedPValue, alternate$Results$PValue)
  expect_equal(alternate$Sensitivity$AdjustedPValue, alternate$Sensitivity$PValue)
  expect_error(FeatureSet_AnalyzeGSEA(sets, c(ranks, a = 1)), "Duplicate")
  expect_error(FeatureSet_AnalyzeGSEA(sets, ranks * 0), "variation")
  expect_warning(obj <- FeatureSet_AnalyzeGSEA(sets, c(abs(ranks), a = 2), algorithm = "simple", duplicate_method = "mean", n_perm = 500), "ties")
  expect_equal(obj$Metadata$ScoreType, "pos")
  expect_equal(unname(obj$Ranking["a"]), 7.5)
})

test_that("modules and signatures use common groups without refitting", {
  sets <- list(a = letters[1:3], b = letters[5:7])
  w <- list(modules = data.frame(Variable = letters[1:8], Module = rep(c("blue", "grey"), each = 4), ModuleMembership = 1:8 / 10))
  obj <- WGCNA_ComputeModuleFeatureSetEnrichment(w, sets, hub_n = 1)
  expect_equal(obj$Hubs$Variable, "d")
  expect_equal(length(obj$Background), 8)
  expect_equal(WGCNA_ComputeModuleFeatureSetEnrichment(w, sets, "submodule")$Status, "No assigned groups")
  mat <- matrix(c(-8, 7, 1:6), dimnames = list(letters[1:8], "PC1"))
  sig <- FeatureSet_AnnotateSignatures(mat, sets, top_n = 2)
  expect_equal(sig$Loadings$Variable, c("a", "b"))
  expect_length(sig$Groups, 2)
  expect_equal(sum(sig$AllLoadings$Contribution), 1)
  fit <- list(LoadingTable = data.frame(Variable = letters[1:8], mat), Scores = data.frame(PC1 = 1:3))
  expect_equal(FeatureSet_AnnotateSignatures(fit, top_n = 2)$Loadings, sig$Loadings)
  df <- data.frame(Variable = letters[1:2], Estimate = c(1, -1), FDR = c(.03, .2), Standardization = "predictor")
  e <- CreateFeatureEvidenceObj(df, list(Same = df, Other = transform(df, Standardization = "both")),
    ora = obj,
    modules = obj, signatures = list(PCA = sig), variables = letters[1:8]
  )
  expect_true(all(e$EvidenceTable$Same_Agreement[1:2]))
  expect_true(all(is.na(e$EvidenceTable$Other_Agreement)))
  expect_equal(e$EvidenceTable$TestStatus[3], "Untested")
  expect_error(CreateFeatureEvidenceObj(rbind(df, df)), "one result")
  expect_equal(nrow(CreateFeatureEvidenceObj(primary = df)$EvidenceTable), 2)
})

test_that("method-specific preprocessing and projections keep feature and row alignment", {
  x <- iris[1:4]
  x[1, 1] <- NA
  sets <- list(FeatureSets = list(A = names(x)[1:3], B = names(x)[2:4]), Panel = names(x))
  obj <- FeatureSet_CreateScoreObject(x, sets,
    methods = c("mean_z", "pca"), min_observed = .5,
    method_strategies = c(pca = "impute"), batch_size = 1
  )
  ref <- FeatureSet_CreateScoreObject(x, sets$FeatureSets, min_observed = .5)
  expect_equal(obj$Scores$A_mean_z, ref$Scores$A_mean_z)
  expect_equal(FeatureSet_ProjectScores(obj, x)$Scores, obj$Scores)
  expect_equal(obj$ParticipantCoverage$Imputed[1], 0)
  expect_equal(sum(obj$ParticipantCoverage$Imputed), 1)
  expect_error(FeatureSet_CreateScoreObject(x, sets, method_strategies = c(pca = "invalid")), "method")
  df <- iris
  df$event <- factor(as.integer(seq_len(nrow(df)) %% 2 == 1))
  models <- FeatureSet_AnalyzeOutcomes(df, c("Petal.Width", "event"), "Sepal.Length",
    Standardization = "none", fdr_scope = "per_outcome", LogisticExponentiate = FALSE
  )
  expect_length(models$Matrices, 2)
  expect_equal(models$Results$Estimate[1], unname(coef(lm(Petal.Width ~ Sepal.Length, df))[2]))
  expect_equal(models$Results$Estimate[2], unname(coef(glm(event ~ Sepal.Length, df, family = binomial()))[2]))
})

test_that("source-specific runs preserve source labels and feed scores and evidence", {
  skip_if_not_installed("fgsea")
  skip_if_not_installed("BiocParallel")
  obj <- list(FeatureSets = list(a = letters[1:10], b = letters[14:26]),
    Coverage = data.frame(FeatureSet = c("a","b"), Source = c("X","Y"), Term = "Shared"))
  ranks <- stats::setNames(seq(-13,12), letters)
  g <- FeatureSet_AnalyzeGSEA(obj, ranks, by_source = TRUE, algorithm = "simple", n_perm = 1000)
  expect_setequal(g$Results$Source, c("X","Y"))
  expect_equal(g$Results$Tests, c(1,1))
  expect_equal(g$Results$FDR, g$Results$PValue)
  e <- CreateFeatureEvidenceObj(gsea = g, variables = letters)
  expect_equal(nrow(e$EvidenceTable),26)
  empty <- FeatureSet_AnalyzeGSEA(obj, ranks, min_size = 20)
  expect_equal(nrow(empty$Results),0)
  expect_equal(nrow(empty$ExcludedSets),2)
  df_x <- as.data.frame(matrix(seq_len(26*20),20,dimnames = list(NULL,letters)))
  expect_true(FeatureSet_CreateScoreObject(df_x,g)$Metadata$exploratory)
})

test_that("per-outcome enrichment uses explicit tested backgrounds", {
  df_a <- data.frame(Variable = letters, FDR = c(rep(.01,3),rep(.9,22),NA))
  fit <- FeatureSet_AnalyzeOutcomes(list(First = df_a,Second = df_a),analysis = "ORA",
    collections = list(A = letters[1:5]))
  expect_equal(fit$Results$Background,c(25,25))
  expect_equal(dim(fit$Matrices[[1]]),c(1L,2L))
})

test_that("size flags count distinct background members independently of hits", {
  sizes <- c(4:6, 9:11, 14:16)
  sets <- stats::setNames(lapply(sizes, function(n) c(letters[seq_len(n)], "a", "outside")), LETTERS[1:9])
  collections <- list(FeatureSets = sets, Coverage = data.frame(
    FeatureSet = names(sets), Source = rep(c("X", "Y", "Z"), each = 3)))
  Run <- function(...) FeatureSet_AnalyzeORA(collections, list(A = "a", B = letters[3:6]), letters,
    cutoff = 1, overlap = NULL, ...)
  fit <- Run()
  expect_equal(fit$Coverage$Size, sizes)
  for (n in c(5, 10, 15)) {
    for (df_table in list(fit$Coverage, fit$Results, fit$Significant)) {
      expect_identical(df_table[[paste0("Meets", n)]], df_table$Size >= n)
    }
  }
  for (df_family in split(fit$Results, fit$Results[c("Group", "Source")])) {
    expect_equal(df_family$FDR, p.adjust(df_family$PValue, "BH"))
  }
  custom <- Run(size_thresholds = c(11, 4, 11))
  expect_equal(custom$Metadata$SizeThresholds, c(11, 4))
  expect_identical(custom$Coverage$Meets11, sizes >= 11)
  plain <- Run(size_thresholds = NULL)
  expect_identical(fit$Results[names(plain$Results)], plain$Results)
  expect_false(any(grepl("^Meets", names(plain$Coverage))))
  for (bad in list(0, -1, NA_real_, Inf, 2.5, "5", numeric())) {
    expect_error(Run(size_thresholds = bad), "size_thresholds")
  }
})

test_that("GSEA flags are descriptive and sensitivity restricts each BH family", {
  skip_if_not_installed("fgsea")
  skip_if_not_installed("BiocParallel")
  sets <- stats::setNames(lapply(c(5, 10, 15, 16, 17, 18), function(n) letters[seq_len(n)]), LETTERS[1:6])
  collections <- list(FeatureSets = sets, Coverage = data.frame(
    FeatureSet = names(sets), Source = rep(c("X", "Y"), 3)))
  Run <- function(...) FeatureSet_AnalyzeGSEA(collections, stats::setNames(seq(-13, 12), letters),
    min_size = 5, algorithm = "simple", n_perm = 500, overlap = NULL, ...)
  fit <- Run()
  plain <- Run(size_thresholds = NULL)
  expect_identical(fit$Results[names(plain$Results)], plain$Results)
  expect_identical(fit$Sensitivity, fit$Results[0, ])
  expect_null(fit$Metadata$SensitivitySize)
  expect_false("SensitivityFDR" %in% names(fit$Results))
  expect_identical(fit$Results$Meets15, fit$Results$Size >= 15)
  legacy <- Run(sensitivity_size = 15)
  expect_identical(legacy$Results[names(fit$Results)], fit$Results)
  for (df_family in split(legacy$Results, legacy$Results$Source)) {
    keep <- df_family$Size >= 15
    expect_equal(df_family$FDR, p.adjust(df_family$PValue, "BH"))
    expect_equal(df_family$SensitivityFDR[keep], p.adjust(df_family$PValue[keep], "BH"))
    expect_true(all(is.na(df_family$SensitivityFDR[!keep])))
  }
})
