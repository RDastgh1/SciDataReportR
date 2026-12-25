ComparisonAuditData <- function() {
  data.frame(
    g = factor(rep(c("A", "B"), each = 20)),
    x = rep(1:5, 8),
    y = rep(1:10, 4) + rep(0:1, each = 20),
    b = rep(c(1, 2, 1, 2), c(14, 6, 7, 13))
  )
}

test_that("adjusted inference separates model p-values from BH and counts complete cases", {
  df_Test <- ComparisonAuditData()
  df_Test$z <- df_Test$x + df_Test$y
  for (show_q in c(TRUE, FALSE)) {
    tbl <- MakeComparisonTable(df_Test, "g", c("y", "b", "z"), covariates = "x",
                               PVar = "PValueFDR", addQ = show_q, AddPairwise = TRUE)
    df_Main <- subset(tbl$Results, TestRole == "Omnibus")
    expected <- stats::p.adjust(df_Main$PValue, "BH")
    expect_equal(df_Main$PValueFDR, expected)
    expect_false(any(df_Main$Significant))
    expect_equal(nrow(tbl$Results), 6)
    if (show_q) expect_equal(tbl$table_body$q.value, expected)
  }
  df_Test$x[1:5] <- NA
  tbl <- MakeComparisonTable(df_Test, "g", c("y", "b"), covariates = "x")
  expect_equal(tbl$Results$N, c(35, 35))
})

test_that("failed models never substitute unadjusted inference", {
  df_Test <- ComparisonAuditData()
  df_Test$x <- as.numeric(df_Test$g)
  tbl <- suppressWarnings(MakeComparisonTable(df_Test, "g", c("y", "b"),
    covariates = "x", addQ = TRUE, AddPairwise = TRUE, AddEffectSize = TRUE))
  expect_true(all(is.na(tbl$Results$PValue)))
  expect_true(all(is.na(tbl$Results$PValueFDR)))
  expect_true(all(tbl$Results$Status == "failed"))
  df_Test <- ComparisonAuditData()
  df_Test$b[1:20] <- 1
  tbl <- suppressWarnings(MakeComparisonTable(df_Test, "g", "b", covariates = "x", AddPairwise = TRUE))
  expect_match(tbl$table_body$Notes, "separation")
  expect_true(all(is.na(tbl$Results$PValue)))
})

test_that("one-sided inference follows group order and shows the tested event", {
  df_Test <- ComparisonAuditData()
  expected <- MakeComparisonTable(df_Test, "g", c("y", "b"), covariates = "x", alternative = "greater")
  withr::local_options(contrasts = c("contr.sum", "contr.poly"))
  tbl <- MakeComparisonTable(df_Test, "g", c("y", "b"), covariates = "x",
    alternative = "greater", Referent = "B", AddPairwise = TRUE)
  expect_equal(tbl$table_body$p.value, expected$table_body$p.value)
  expect_equal(tbl$table_body$pw_1, expected$table_body$p.value)
  expect_match(tbl$table_body$stat_1[2], "30%")
  expect_match(tbl$table_body$Notes[2], "Event = 2")
  both <- MakeComparisonTable(df_Test, "g", "b", ShowPositiveBinaryOnLabel = FALSE)
  expect_equal(sum(both$table_body$row_type == "level"), 2)
  df_Test <- rbind(df_Test, data.frame(g = "C", y = NA, x = 1, b = NA))
  tbl <- suppressWarnings(MakeComparisonTable(df_Test, "g", "y", alternative = "greater"))
  expect_equal(tbl$table_body$p.value, stats::t.test(y ~ g, df_Test)$p.value)
})

test_that("explicit types, ID validation and reproducible categorical tests work", {
  df_Test <- ComparisonAuditData()
  expect_error(MakeComparisonTable(df_Test, "g", "y", id_var = "x"), "one row")
  tbl <- MakeComparisonTable(df_Test, "g", "b", continuous_vars = "b")
  expect_equal(tbl$table_body$p.value, stats::t.test(b ~ g, df_Test)$p.value)
  df_Test$b[1:20] <- 1
  tbl <- MakeComparisonTable(df_Test, "g", "b", alternative = "greater", CatMethod = "chisq")
  expect_match(tbl$table_body$Test, "proportion")
  df_Test$m <- factor(rep(1:3, length.out = 40))
  Compare <- function() MakeComparisonTable(df_Test, "g", "m", covariates = "x",
    MultiCatAdjusted = "none", CatMethod = "fisher", AddPairwise = TRUE)
  tbl <- Compare()
  expect_equal(tbl$table_body$p.value[1], Compare()$table_body$p.value[1])
  expect_equal(tbl$table_body$p.value[1], tbl$table_body$pw_1[1])
})

test_that("Fisher comparisons contribute one result per requested pair", {
  df_Test <- ComparisonAuditData()
  df_Test$g <- factor(rep(c("A", "B", "C", "C"), 10))
  tbl <- MakeComparisonTable(df_Test, "g", "b", AddPairwise = TRUE, CatMethod = "fisher")
  df_Pairs <- subset(tbl$Results, TestRole == "Pairwise")
  expect_equal(nrow(df_Pairs), 3)
  expect_equal(anyDuplicated(df_Pairs$Term), 0L)
  expect_equal(df_Pairs$PValueFDR, stats::p.adjust(df_Pairs$PValue, "BH"))
})
