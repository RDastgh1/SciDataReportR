test_that("volcano effects follow factor levels independently of session contrasts", {
  df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
  df_All$Copy <- df_All$Diagnosis
  df_All$Diagnosis <- factor(df_All$Diagnosis, levels = c("Impaired", "Unused", "Control"))
  for (method in c("contr.treatment", "contr.sum", "contr.helmert")) {
    withr::local_options(contrasts = c(method, "contr.poly"))
    for (metric in c("cohens_d", "log2fc")) {
      fit <- PlotVolcanoEffects(df_All, "tau", "Diagnosis", EffectMetric = metric,
        covariates = "age")$Results
      df_Used <- subset(df_All, complete.cases(tau, Diagnosis, age))
      y <- if (metric == "log2fc") log2(df_Used$tau) else scale(df_Used$tau)
      model <- lm(y ~ I(as.numeric(Diagnosis == "Control")) + age, data = df_Used)
      expect_equal(fit$Effect, unname(coef(model)[2]))
      expect_equal(fit$PValue, summary(model)$coefficients[2, 4])
      expect_equal(fit$Group1Level, "Impaired")
    }
  }
  expect_warning(bad <- PlotVolcanoEffects(df_All, c("Ab_42", "tau"), "Diagnosis",
    covariates = "Copy"), "not estimable")
  expect_true(all(bad$Results$Status == "failed"))
  expect_true(all(is.na(bad$Results$PValue)))
  expect_match(bad$Results$Reason, "not estimable")
})

test_that("categorical tests switch below five and keep the same magnitude", {
  for (n in c(4, 5, 6)) {
    counts <- matrix(c(n - 2, n + 2, n + 2, n - 2), nrow = 2)
    df_Test <- data.frame(Group = factor(rep(c("A", "B"), each = 2*n)),
      Marker = factor(rep(c("a","b","a","b"), as.vector(counts))))
    expected <- if (n < 5) fisher.test(counts) else chisq.test(counts, correct = FALSE)
    bars <- PlotAssociations(df_Test, "Marker", "Group")
    table <- MakeComparisonTable(df_Test, "Group", "Marker")
    matrix_plot <- PlotPairwiseMiningMatrix(df_Test, "Group", "Marker", "A", continuity_correction = FALSE)
    for (result in list(bars$Results, table$Results, matrix_plot$Results)) {
      expect_equal(result$MinExpected, n)
      expect_equal(result$PValue, expected$p.value)
      expect_match(result$Test, if (n < 5) "Fisher" else "Pearson")
    }
    forced <- PlotPairwiseMiningMatrix(df_Test, "Group", "Marker", "A", CatMethod = "fisher")
    expect_equal(forced$Results$CramersV, matrix_plot$Results$CramersV)
    expect_equal(forced$Results$PValue, fisher.test(counts)$p.value)
  }
})

test_that("common samples are outcome specific and retain source rows and IDs", {
  df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
  df_All$ID <- seq_len(nrow(df_All))
  df_All$AXL[1] <- Inf
  df_All$Other <- df_All$Diagnosis
  df_All$Other[1:20] <- NA
  vars_Markers <- c("tau", "AXL")
  screen <- Biomarker_ScreenPerformance(df_All, c("Diagnosis", "Other"), vars_Markers,
    covariates = "age", positive_level = "Impaired", id_var = "ID",
    AnalysisSample = "common", CIBootstrapR = 0)
  for (fit in screen$Evaluations) {
    keep <- complete.cases(df_All[c(fit$Metadata$OutcomeVariable, vars_Markers, "age")]) & is.finite(df_All$AXL)
    expect_equal(fit$Predictions$Row, which(keep))
    expect_equal(fit$Metadata$ExcludedRows, which(!keep))
    expect_equal(fit$Metadata$NParticipants, sum(keep))
    expect_equal(fit$Metadata$NMissing, sum(!keep))
  }
  expect_equal(length(screen$Evaluations), 4L)
  expect_false(screen$Metadata$PairwiseCompleteCases)
})

test_that("genotype pairs retain the method and expected count for each comparison", {
  df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
  tab <- MakeComparisonTable(df_All, "Genotype", "Diagnosis", AddPairwise = TRUE)
  df_Pairs <- subset(tab$Results, TestRole == "Pairwise")
  expect_equal(nrow(df_Pairs), 15L)
  for (i in seq_len(nrow(df_Pairs))) {
    keep <- df_All$Genotype %in% c(df_Pairs$ReferenceLevel[i], df_Pairs$ComparisonLevel[i])
    counts <- table(df_All$Diagnosis[keep], droplevels(df_All$Genotype[keep]))
    smallest <- min(suppressWarnings(chisq.test(counts))$expected)
    expect_equal(df_Pairs$MinExpected[i], smallest)
    expect_match(df_Pairs$Test[i], if (smallest < 5) "Fisher" else "Pearson")
  }
})

test_that("common samples report a lost outcome level and preserve the default", {
  df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
  df_All$tau[df_All$Diagnosis == "Impaired"] <- NA
  expect_warning(bad <- Biomarker_ScreenPerformance(df_All, "Diagnosis", c("AXL", "tau"),
    AnalysisSample = "common", CIBootstrapR = 0), "fewer than two")
  expect_equal(bad$Metadata$AnalysisSample, "common")
  expect_true(all(bad$FailureTable$Status == "failed"))
  expect_equal(nrow(bad$FailureTable), 2L)
  default <- Biomarker_ScreenPerformance(df_All, "Diagnosis", c("AXL", "Ab_42"),
    positive_level = "Impaired", CIBootstrapR = 0)
  expect_true(default$Metadata$PairwiseCompleteCases)
  expect_equal(length(unique(default$PerformanceTable$N)), 2L)
})
