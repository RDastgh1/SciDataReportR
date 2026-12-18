test_that("data output contains ordered rounded statistics and labels", {
  skip_if_not_installed("summarytools")
  df_Test <- data.frame(first = c(1:6, NA, NA, NA, NA), second = c(rep(0, 9), 100))
  df_Test$first <- sjlabelled::set_label(df_Test$first, "First measure")
  df_Test$second <- sjlabelled::set_label(df_Test$second, "Second measure")
  vars_Test <- c("second", "first")
  df_Result <- CreateSummaryTable(df_Test, vars_Test, digits = 1, Output = "data", SkewnessThreshold = 1)
  expect_identical(class(df_Result), "data.frame")
  expect_identical(names(df_Result), c("Variable", "Label", "N", "PctValid", "Mean", "SD", "Median", "IQR", "Min", "Max", "Skewness", "Kurtosis", "FlagSkewness", "FlagKurtosis", "FlagIQR", "FlagMissing"))
  expect_identical(df_Result$Variable, vars_Test)
  expect_identical(df_Result$Label, c("Second measure", "First measure"))
  expect_identical(row.names(df_Result), c("1", "2"))
  expect_true(df_Result$FlagSkewness[1])
  expect_true(df_Result$FlagMissing[2])
  expect_equal(df_Result$N, c(10, 6))
  expect_equal(df_Result$PctValid, c(100, 60))
  expect_equal(df_Result$SD, round(df_Result$SD, 1))
  expect_identical(CreateSummaryTable(df_Test, vars_Test, Relabel = FALSE, Output = "data")$Label, vars_Test)
  expect_error(CreateSummaryTable(df_Test, Output = "invalid"), "arg")
})

test_that("flags follow rounded statistics and undefined values remain missing", {
  skip_if_not_installed("summarytools")
  df_Test <- data.frame(constant = rep(1, 10), partial = c(1:7, NA, NA, NA))
  df_Result <- CreateSummaryTable(df_Test, Output = "data", MissingThreshold = 70)
  expect_false(df_Result$FlagMissing[2])
  expect_true(is.na(df_Result$FlagIQR[1]))
  expect_true(is.na(df_Result$FlagSkewness[1]))
  expect_true(is.na(df_Result$FlagKurtosis[1]))
  expect_true(all(vapply(df_Result[c("FlagSkewness", "FlagKurtosis", "FlagIQR", "FlagMissing")], is.logical, logical(1))))
})

test_that("HTML output preserves its class and responds to thresholds", {
  skip_if_not_installed("summarytools")
  skip_if_not_installed("kableExtra")
  df_Test <- data.frame(skewed = c(rep(0, 9), 100), partial = c(1:6, rep(NA, 4)))
  default <- CreateSummaryTable(df_Test)
  explicit <- CreateSummaryTable(df_Test, Output = "html")
  expect_identical(class(explicit), class(default))
  expect_identical(explicit, default)
  modified <- CreateSummaryTable(df_Test, Output = "html", SkewnessThreshold = 1, MissingThreshold = 80)
  expect_match(as.character(modified), "background-color: yellow", fixed = TRUE)
  expect_match(as.character(modified), "background-color: red", fixed = TRUE)
  expect_match(as.character(modified), "over 20%", fixed = TRUE)
})

test_that("ordinal conversion preserves requested output order", {
  skip_if_not_installed("summarytools")
  df_Test <- data.frame(number = 1:4, ordinal = ordered(c("low", "high", "low", "high")))
  df_Result <- CreateSummaryTable(df_Test, c("ordinal", "number"), TreatOrdinalAs = "Continuous", Output = "data")
  expect_identical(df_Result$Variable, c("ordinal", "number"))
  df_Excluded <- CreateSummaryTable(df_Test, c("ordinal", "number"), TreatOrdinalAs = "Exclude", Output = "data")
  expect_identical(df_Excluded$Variable, "number")
})

test_that("piped labelled summaries return silently with unchanged statistics", {
  skip_if_not_installed("summarytools")
  df_Raw <- SampleData
  df_Raw$score <- rep_len(0:3, nrow(df_Raw))
  df_Score <- subset(SampleVariableTypes, Variable == "age")
  df_Score$Variable <- "score"
  df_Score$Label <- "Sleep score"
  df_Score$Recode <- "Yes"
  df_Score$Code <- "0 = Never; 1 = Sometimes; 2 = Often; 3 = Always"
  df_Data <- RevalueData(df_Raw, rbind(SampleVariableTypes, df_Score))$RevaluedData
  expect_true(is.numeric(df_Data$score))
  expect_length(attr(df_Data$score, "labels"), 4)

  MakeDistributionTable <- function(vars) {
    CreateSummaryTable(
      df_Data, variables = vars, Output = "data", TreatOrdinalAs = "Continuous",
      SkewnessThreshold = 2, KurtosisThreshold = 7
    ) %>% identity()
  }

  vars_Test <- c("score", "age")
  df_Expected <- CreateSummaryTable(
    df_Data, variables = vars_Test, Output = "data", TreatOrdinalAs = "Continuous",
    SkewnessThreshold = 2, KurtosisThreshold = 7
  )
  expect_silent(df_Result <- MakeDistributionTable(vars_Test))
  expect_identical(df_Result, df_Expected)
})
