test_that("display choices preserve test estimates, intervals and absolute effects", {
  df_Test <- data.frame(g = factor(rep(c("A", "B"), each = 20)), x = c(5:24, 1:20),
    event = factor(c(rep(0, 18), 1, 1, rep(0, 15), rep(1, 5))))
  Fit <- function(...) MakeComparisonTable(df_Test, "g", c("x", "event"), ...)
  hidden <- Fit()
  shown <- Fit(AddEffectSize = TRUE)
  signed <- Fit(AddEffectSize = TRUE, SignedEffectSize = TRUE)
  df_Main <- hidden$Results
  expect_identical(hidden$Results, shown$Results)
  expect_identical(hidden$Results, signed$Results)
  for (field in c("PValue", "PValueFDR", "Estimate", "ConfLow", "ConfHigh", "N",
                  "effect_size", "signed_effect_size", "ES_Method", "Group1", "Group2")) {
    expect_identical(df_Main[[field]], shown$Results[[field]])
    expect_identical(df_Main[[field]], signed$Results[[field]])
  }
  welch <- stats::t.test(x ~ g, df_Test)
  fisher <- stats::fisher.test(table(df_Test$event, df_Test$g))
  expect_equal(df_Main$Estimate, c(4, unname(fisher$estimate)))
  expect_equal(df_Main$PValue, c(welch$p.value, fisher$p.value))
  expect_equal(df_Main$ConfLow, c(welch$conf.int[1], fisher$conf.int[1]))
  expect_equal(df_Main$ConfHigh, c(welch$conf.int[2], fisher$conf.int[2]))
  expect_equal(signed$table_body$effect_size[1], -4 / sd(1:20))
  expect_true(is.na(df_Main$signed_effect_size[2]))
  expect_equal(df_Main$effect_size[1], 4 / sd(1:20))
  expect_equal(Fit(Referent = "B")$Results$signed_effect_size, df_Main$signed_effect_size)
  df_Test$g <- stats::relevel(df_Test$g, "B")
  expect_equal(Fit()$Results$signed_effect_size, -df_Main$signed_effect_size)
  raw <- Plot2GroupStats(df_Test, "x", impClust = "B", normalClust = "A", group_var = "g",
    x_axis = "signed_effect")
  saved <- Plot2GroupStats(Fit(), variables = "x", x_axis = "signed_effect")
  expect_equal(raw$pvaltable$xvar, saved$pvaltable$xvar)
  expect_identical(raw$Results$Predictor, "g")
})

test_that("both plots retain the fitted contrast, main tests and full BH family", {
  set.seed(2701)
  df_Test <- data.frame(g = factor(rep(c("A", "B"), each = 30)),
    age = c(1:30, 10:39), y = rnorm(60), z = rnorm(60))
  df_Test$x <- df_Test$age - 2 * (df_Test$g == "B") + rnorm(60)
  df_Test$age[5] <- NA
  expect_gt(diff(tapply(df_Test$x, df_Test$g, mean)), 0)
  fit <- stats::lm(x ~ g + age, data = df_Test)
  expected <- unname(stats::coef(fit)[2] / stats::sigma(fit))
  expect_lt(expected, 0)
  comparison <- MakeComparisonTable(df_Test, "g", c("x", "y", "z"),
    covariates = "age", AddPairwise = TRUE)
  df_Main <- subset(comparison$Results, TestRole == "Omnibus")
  adjusted <- stats::p.adjust(df_Main$PValue, "BH")
  p <- PlotPValueComparisons(comparison, variables = "x", x_axis = "signed_effect")
  q <- Plot2GroupStats(comparison, variables = "x", x_axis = "signed_effect")
  for (plot in list(p, q)) {
    expect_equal(plot$Results$PValueFDR, adjusted[1])
    expect_equal(plot$Results$N, 59)
    expect_equal(plot$Metadata$Source, comparison$Metadata)
  }
  expect_equal(p$data$xvar, expected)
  expect_equal(q$pvaltable$xvar, expected)
  expect_null(q$data_used)
  raw <- Plot2GroupStats(df_Test, c("x", "y", "z"), impClust = "B", normalClust = "A",
    group_var = "g", mct_args = list(covariates = "age"), x_axis = "signed_effect", sort_by = "none")
  expect_equal(raw$pvaltable$xvar[1], expected)
  expect_equal(raw$Results$PValueFDR, adjusted)
  expect_error(Plot2GroupStats(comparison, impClust = "A"), "factor order")
  comparison$Results$signed_effect_size <- NULL
  expect_error(PlotPValueComparisons(comparison, x_axis = "signed_logp"), "saved direction")
  expect_equal(PlotPValueComparisons(comparison)$Results$PValueFDR, adjusted)
})

test_that("rank direction follows pairwise ranks, including ties", {
  df_Test <- data.frame(g = factor(rep(c("A", "B"), c(8, 9))),
    x = c(1:7, 500, 4:12))
  values <- with(df_Test, outer(x[g == "B"], x[g == "A"], "-"))
  comparison <- suppressWarnings(MakeComparisonTable(df_Test, "g", "x", Parametric = FALSE))
  expect_equal(comparison$Results$signed_effect_size, mean(sign(values)))
  expect_gt(PlotPValueComparisons(comparison, x_axis = "signed_logp")$data$xvar, 0)
})

test_that("both ordinal results survive plotting without signing Cramer's V", {
  df_Test <- data.frame(g = factor(rep(c("A", "B"), each = 30)),
    severity = ordered(c(rep(1:3, c(15, 10, 5)), rep(1:3, c(5, 10, 15)))))
  both <- Plot2GroupStats(df_Test, "severity", impClust = "B", normalClust = "A",
    group_var = "g", mct_args = list(TreatOrdinalAs = "Both"), x_axis = "logp")
  expect_equal(nrow(both$pvaltable), 2L)
  expect_warning(p <- Plot2GroupStats(both$table, x_axis = "signed_effect"), "No direction")
  expect_equal(nrow(p$Results), 2L)
  expect_equal(nrow(p$pvaltable), 1L)
})

test_that("statistics HTML matches outcomes with duplicate labels and matrix counts use the fit", {
  skip_if_not_installed("xml2")
  skip_if_not_installed("arsenal")
  skip_if_not_installed("kableExtra")
  df_Test <- data.frame(g = factor(rep(c("A", "B"), each = 10)), age = rep(1:5, 4),
                        x = 1:20, y = rep(1:10, 2))
  df_Test$age[1] <- NA
  attr(df_Test$x, "label") <- attr(df_Test$y, "label") <- "Same"
  raw <- Plot2GroupStats(df_Test, c("x", "y"), impClust = "B", normalClust = "A",
    group_var = "g", x_axis = "logp")
  expect_equal(raw$Results$OutcomeLabel, c("Same", "Same"))
  expect_equal(PlotPValueComparisons(raw$table)$data$VarLabel, c("Same", "Same"))
  HTML <- CreateStatisticsTable(df_Test[c("g", "x", "y")], "g")
  cells <- xml2::xml_find_all(xml2::read_html(as.character(HTML)), "//tr[td/strong]/td[last()]")
  p <- trimws(xml2::xml_text(cells))
  expect_match(p[1], "<\\s*0.001")
  expect_equal(as.numeric(p[2]), 1)
  df_Result <- PlotPairwiseMiningMatrix(df_Test, "g", "x", "A", covariates = "age")$Results
  expect_equal(df_Result$NGroup, 10)
  expect_equal(df_Result$NReferent, 9)
  expect_equal(df_Result$N, 19)
})
