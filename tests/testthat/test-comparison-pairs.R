ComparisonPairFixture <- function() {
  set.seed(50)
  df_Test <- data.frame(g = factor(rep(LETTERS[1:3], c(10,30,60))), x = rnorm(100))
  df_Test$y <- rnorm(100, sd = ifelse(df_Test$g == "A", 3, 1)) + 0.3 * df_Test$x
  df_Test$z <- rnorm(100)
  df_Test$x[c(2,13,56)] <- NA
  df_Test$z[c(1,11,12)] <- NA
  df_Test
}

CheckComparisonPairs <- function(df_Test, ref = "A", vars_y = c("y","z"), ...) {
  heat <- MakePairwiseHeatmap(df_Test, "g", vars_y, ref, adjust_method = "bonferroni", ...)
  tbl <- MakeComparisonTable(df_Test, "g", vars_y, Referent = ref, AddPairwise = TRUE, ...)
  df_Pairs <- subset(tbl$Results, TestRole == "Pairwise")
  expect_true(all(heat$Results$TestRole == "Pairwise"))
  for (column in c("Outcome","Term","ReferenceLevel","ComparisonLevel","PValue",
                   "AdjustedPValue","PValueFDR","N","NGroup","NReferent","Status","Significant")) {
    expect_equal(heat$Results[[column]], df_Pairs[[column]], info = column)
  }
  expect_equal(heat$Results$AnalysisDifference, df_Pairs$Estimate)
  expect_equal(heat$Diagnostics$Coverage, tbl$Diagnostics$Coverage)
  expect_equal(heat$Results$Significant, nzchar(heat$Plot$data$SignificanceLabel))
  list(heat = heat, tbl = tbl)
}

test_that("raw-scale inference is independent of display standardization", {
  df_Test <- ComparisonPairFixture()
  df_AB <- droplevels(subset(df_Test, g != "C"))
  welch <- CheckComparisonPairs(df_Test)
  expect_equal(welch$heat$Results$PValue[1], t.test(y ~ g, df_AB)$p.value)
  expect_equal(welch$heat$Results$N, c(40,70,37,69))
  rank <- CheckComparisonPairs(df_Test, Parametric = FALSE)
  expect_equal(rank$heat$Results$PValue[1], wilcox.test(y ~ g, df_AB)$p.value)
  expect_true(all(is.na(rank$heat$Results$StandardError)))
  robust <- CheckComparisonPairs(df_Test, covariates = "x")
  expect_equal(robust$heat$Results$N, c(97,97,94,94))
  CheckComparisonPairs(df_Test, ref = "C", Parametric = FALSE, covariates = "x")
  df_Test$y <- exp(df_Test$y)
  CheckComparisonPairs(df_Test, covariates = "x", log_vars = "y", ancova_method = "HC3_residual")
})

test_that("named referents fix the displayed sign, factor order fixes the hypothesis", {
  df_Test <- droplevels(subset(ComparisonPairFixture(), g != "C"))
  for (covs in list(NULL,"x")) {
    a <- CheckComparisonPairs(df_Test, "A", "y", alternative = "greater", covariates = covs)
    b <- CheckComparisonPairs(df_Test, "B", "y", alternative = "greater", covariates = covs)
    expect_equal(a$heat$Results$PValue, b$heat$Results$PValue)
    expect_equal(a$heat$Results$AnalysisDifference, -b$heat$Results$AnalysisDifference)
    expect_equal(b$tbl$table_body$p.value, b$tbl$table_body$pw_1)
  }
})

test_that("a corrected value above the cutoff is neither bold nor starred", {
  df_Test <- ComparisonPairFixture()
  df_Test$y <- df_Test$y - 0.1 * (df_Test$g == "C")
  both <- CheckComparisonPairs(df_Test, vars_y = "y", covariates = "x", ancova_method = "classical")
  row <- both$heat$Results[2,]
  expect_lt(row$PValue, 0.05)
  expect_gt(row$AdjustedPValue, 0.05)
  expect_false(row$Significant)
  raw <- MakePairwiseHeatmap(df_Test, "g", "y", "A", covariates = "x", ancova_method = "classical")
  expect_equal(raw$Results$AdjustedPValue, raw$Results$PValue)
  expect_true(raw$Results$Significant[2])
  expect_true(nzchar(raw$Results$SignificanceLabel[2]))
  expect_false(grepl("__",gtsummary::as_tibble(both$tbl)[["**C - A**"]][1]))
  heat <- MakePairwiseHeatmap(df_Test,"g","y","A",covariates="x",ancova_method="classical",
    adjust_method ="bonferroni", adjusted_outline=TRUE, Pthresh=0.08)
  expect_true(heat$Results$IsAdjustedSignificant[2])
  expect_true(nzchar(heat$Results$SignificanceLabel[2]))
  expect_identical(heat$Results$Significant,heat$Results$IsAdjustedSignificant)
})

test_that("failed contrasts agree and invalid scaling cannot generate a test", {
  df_Test <- ComparisonPairFixture()
  df_Test$x <- as.numeric(seq_len(nrow(df_Test)) == 1)
  unstable <- suppressWarnings(CheckComparisonPairs(df_Test, vars_y = "y",covariates = "x"))
  expect_true(all(is.na(unstable$tbl$Results$PValue)))
  expect_true(all(unstable$heat$Results$ModelStatus == "Failed"))
  expect_true(all(grepl("leverage",unstable$heat$Results$Reason)))
  df_Test$x <- as.numeric(df_Test$g)
  singular <- suppressWarnings(CheckComparisonPairs(df_Test, covariates = "x"))
  expect_true(all(singular$heat$Results$Status == "failed"))
  df_Test <- ComparisonPairFixture()
  df_Test$x[df_Test$g == "B"] <- NA
  partial <- suppressWarnings(CheckComparisonPairs(df_Test, covariates = "x"))
  expect_equal(partial$heat$Results$Status,c("failed","ok","failed","ok"))
  expect_equal(partial$heat$Results$PValue[2],partial$heat$Results$AdjustedPValue[2])
  df_Test$y[df_Test$g == "A"] <- 2
  heat <- suppressWarnings(MakePairwiseHeatmap(df_Test,"g",c("y","z"),"A"))
  expect_true(all(heat$Results$N[1:2] == 0))
  expect_equal(heat$Results$N,heat$Results$NCompleteModel)
  expect_true(all(is.na(heat$Results$PValue[1:2])))
  expect_true(all(heat$Results$Status[3:4] == "ok"))
})

test_that("heatmap adjustment families and BH remain separate", {
  df_Test <- ComparisonPairFixture()
  for (scope in c("per_group","per_variable","matrix","none")) {
    heat <- MakePairwiseHeatmap(df_Test,"g",c("y","z"),"A",adjust_scope=scope,
      adjust_method ="holm",PVar="PValueFDR")
    df_R <- heat$Results
    family <- switch(scope, per_group=df_R$Group, per_variable=df_R$Outcome,
                     matrix=rep(1,4), none=seq_len(4))
    expected <- ave(df_R$PValue,family,FUN=function(p) p.adjust(p,"holm"))
    expect_equal(df_R$AdjustedPValue,expected)
    if (scope=="none") family <- rep(1,4)
    expect_equal(df_R$PValueFDR,ave(df_R$PValue,family,FUN=function(p) p.adjust(p,"BH")))
  }
})

test_that("missing grouping and explicit two-value measurements have clear contracts", {
  df_Test <- ComparisonPairFixture()
  df_Test$b <- rep(1:2,50)
  expect_error(MakePairwiseHeatmap(df_Test,"g","b","A"),"continuous_vars")
  CheckComparisonPairs(df_Test,vars_y="b",continuous_vars="b")
  expect_error(MakePairwiseHeatmap(df_Test,"g","y","A",id_var="g"),"one row")
  df_Test$g[] <- NA
  heat <- suppressWarnings(MakePairwiseHeatmap(df_Test,"g","y","A"))
  expect_true(all(heat$Results$Status=="failed"))
  expect_true(all(heat$Results$N==0))
})
