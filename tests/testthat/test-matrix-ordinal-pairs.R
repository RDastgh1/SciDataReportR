test_that("mining tests the two representations only against other variables", {
  df_Visits <- data.frame(
    group = factor(rep(c("A", "B"), each = 60)),
    severity = ordered(rep(1:3, 40)),
    marker = sin(1:120),
    site = ordered(rep(c(NA, 1, 2, 3), 30))
  )
  vars_All <- names(df_Visits)
  expect_no_warning(screen <- PlotMiningMatrix(df_Visits, vars_All,
    covariates = "site", TreatOrdinalAs = "Both"))
  df_Results <- screen$Results
  expect_equal(nrow(df_Results), 10L)
  expect_true(all(df_Results$Status == "ok"))
  expect_true(all(df_Results$N == 120))
  expect_false(any(grepl("site", c(df_Results$Outcome, df_Results$Predictor))))
  expect_false(any(grepl("severity", df_Results$Outcome) &
    grepl("severity", df_Results$Predictor)))
  expect_equal(nrow(screen$Unadjusted$Missing), 0L)
  expect_no_warning(single <- PlotMiningMatrix(df_Visits, "severity", TreatOrdinalAs = "Both"))
  expect_equal(nrow(single$Results), 0L)
  excluded <- PlotMiningMatrix(df_Visits, "severity", "marker", TreatOrdinalAs = "Exclude")
  expect_equal(nrow(excluded$Results), 0L)
})

test_that("intentional ordinal exclusions do not generate failed matrix tests", {
  df_Visits <- data.frame(
    group = factor(rep(1:2, each = 60)),
    site = factor(rep(1:3, 40)),
    severity = ordered(rep(1:4, 30)),
    marker = sin(1:120)
  )
  expect_no_warning(chi <- PlotChiSqCovar(df_Visits, c("group", "severity"),
    "site", TreatOrdinalAs = "Exclude"))
  expect_no_warning(anova <- PlotAnovaRelationshipsMatrix(df_Visits, c("group", "severity"),
    "marker", TreatOrdinalAs = "Exclude"))
  expect_no_warning(point <- PlotPointCorrelationsHeatmap(df_Visits, c("group", "severity"),
    "marker", TreatOrdinalAs = "Exclude"))
  for (result in list(chi, anova, point)) {
    expect_equal(nrow(result$Results), 1L)
    expect_true(all(result$Results$Status == "ok"))
  }
})

test_that("categorical pairs use each complete participant once for both statistics", {
  df_Visits <- data.frame(
    group = factor(rep(c("A", "B"), each = 60), levels = c("A", "B", "unused")),
    outcome = factor(rep(c("yes", "no", "yes", "no"), c(45, 15, 20, 40))),
    exposure = factor(rep(1:2, 60)),
    status = factor(rep(1:3, 40)),
    site = factor(rep(c("A", "B"), 60))
  )
  df_Visits$site[1:15] <- NA
  df_Visits$status[28] <- NA
  expect_no_warning(fit <- PlotChiSqCovar(df_Visits, c("group", "exposure"),
    c("outcome", "status"), covariates = "site"))
  expect_equal(nrow(fit$Results), 4L)
  for (i in seq_len(nrow(fit$Results))) {
    result <- fit$Results[i, ]
    df_Pair <- droplevels(stats::na.omit(df_Visits[c(result$Predictor, result$Outcome, "site")]))
    counts <- table(df_Pair[[1]], df_Pair[[2]])
    test <- stats::chisq.test(counts)
    pearson <- stats::chisq.test(counts, correct = FALSE)
    expect_equal(result$N, sum(counts))
    expect_equal(result$PValue, test$p.value)
    expect_equal(result$MinExpected, min(test$expected))
    expect_equal(result$Estimate, sqrt(unname(pearson$statistic) / sum(counts)))
  }
})
