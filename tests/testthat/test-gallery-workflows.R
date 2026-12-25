test_that("IQR limits use pooled values by default and separate groups on request", {
  df_Test <- data.frame(id = sprintf("P%02d", 1:14),
    g = rep(c("A", "B"), each = 7), x = c(1:5, 16, NA, 100:105, 145))
  pooled <- IQROutliers(df_Test, "x", "id", "g")
  separate <- IQROutliers(df_Test, "x", "id", "g", iqr_scope = "within_group")
  expect_equal(pooled$outlierdf$id, character())
  expect_equal(separate$outlierdf$id, c("P06", "P14"))
  expect_identical(pooled$outlierdf, IQROutliers(df_Test, "x", "id", "g",
    iqr_scope = "overall")$outlierdf)
  expect_error(IQROutliers(df_Test, "x", iqr_scope = "within_group"), "group")
  expect_error(IQROutliers(df_Test, "x", group = "unknown"), "Group column")
  df_Test$g[6] <- NA
  expect_equal(IQROutliers(df_Test, "x", "id", "g",
    iqr_scope = "within_group")$outlierdf$id, "P14")
  # The upper fence equals 5. Only observations beyond it are outliers.
  expect_equal(nrow(IQROutliers(data.frame(x = c(0, 0, 1, 2, 5)), "x")$outlierdf), 0L)
  df_Small <- data.frame(g = c(rep("A", 6), "B", "C"), x = c(rep(3,5),9,1,NA))
  expect_equal(IQROutliers(df_Small, "x", group = "g",
    iqr_scope = "within_group")$outlierdf$x, 9)
})

test_that("interactive points retain their own IDs and measured values", {
  skip_if_not_installed("plotly")
  df_Test <- data.frame(id = c("One", "Two", "Three", NA, "Five", "Six", "Seven", "Eight"),
    x = c(1:4, 3, 3, 90, 90))
  Hover <- function(result) {
    widget <- plotly::ggplotly(result$p, tooltip = "text")
    traces <- plotly::plotly_build(widget)$x$data
    unlist(lapply(traces, function(trace) if (identical(trace$mode, "markers")) trace$text))
  }
  points <- Hover(IQROutliers(df_Test, "x", "id"))
  expect_length(points, 8)
  expect_true(any(grepl("Seven.*90.*Yes", points)))
  expect_true(any(grepl("Eight.*90.*Yes", points)))
  expect_true(any(grepl("One.*1.*No", points)))
  expect_false(any(grepl("ID:", Hover(IQROutliers(df_Test, "x")))))
})

test_that("categorical counts and the plot distinguish real and missing labels", {
  df_Test <- data.frame(g = factor(c("Missing", "A", NA, "A"),
    levels = c("A", "Missing", "unused")), b = c(TRUE, FALSE, TRUE, NA))
  attr(df_Test$g, "label") <- "Study group"
  plot <- PlotCategoricalDistributions(df_Test, c("g", "b"))
  df_Count <- PlotCategoricalDistributions(df_Test, c("g", "b"), Output = "data")
  expect_s3_class(plot, "ggplot")
  expect_equal(df_Count$N, plot$data$n)
  expect_equal(df_Count$Percent, 100 * plot$data$prop)
  expect_equal(df_Count$N[df_Count$Variable == "g"], c(2, 1, 1))
  expect_equal(sum(df_Count$IsMissing), 2L)
  expect_true(all(df_Count$MissingN == 1 & df_Count$MissingPercent == 25))
  expect_true(all(df_Count$Label[df_Count$Variable == "g"] == "Study group"))
  expect_equal(anyDuplicated(plot$data$FillKey), 0L)
  expect_false("unused" %in% df_Count$Level)
})

test_that("category mappings use names, detect conflicts and preserve vector input", {
  vars_Test <- c("x", "y")
  df_Key <- data.frame(Variable = c("y", "x"), Subcategory = c("B", "A"))
  expected <- c(x = "A", y = "B")
  expect_identical(ScidrVariableCategories(df_Key, "Subcategory", vars_Test), expected)
  expect_identical(ScidrVariableCategories(rev(expected), "Category", vars_Test), expected)
  expect_identical(ScidrVariableCategories(unname(expected), "Category", vars_Test), expected)
  expect_error(ScidrVariableCategories(df_Key, "Domain", vars_Test), "CategoryColumn")
  expect_error(ScidrVariableCategories(c(x = "A", x = "C"), "Category", vars_Test), "conflicting")
  expect_warning(ScidrVariableCategories(df_Key[1, ], "Subcategory", vars_Test), "Missing categories for: x")
  expect_identical(unname(ScidrVariableCategories(df_Key, "Subcategory", vars_Test,
    c(".scidr_ordinal_categorical_y", ".scidr_ordinal_continuous_y"))), c("B", "B"))
})

test_that("codebook annotations agree across four plots and preserve comparisons", {
  df_Test <- droplevels(iris[1:100, ])
  vars_Test <- names(df_Test)[1:3]
  df_Key <- data.frame(Variable = c(rev(vars_Test), "Extra"), Subcategory = c("B", "A", "A", "AA"))
  saved <- MakeComparisonTable(df_Test, "Species", vars_Test)
  options <- list(VariableCategories = df_Key, CategoryColumn = "Subcategory")
  z <- do.call(PlotZScore, c(list(df_Test, TargetVar = "Species", variables = vars_Test), options))
  beta <- do.call(PlotBetaProfile, c(list(df_Test, vars_Test, "Petal.Width"), options))
  two <- do.call(Plot2GroupStats, c(list(saved), options))
  p <- do.call(PlotPValueComparisons, c(list(saved), options))
  for (plot in list(z, beta$Plot, two$plot, p)) {
    scale <- ggplot2::ggplot_build(plot)$plot$scales$get_scales("colour")
    expect_equal(unname(scale$map(c("A", "B"))), unname(.SciDataColorValues(3)[c(1, 3)]))
  }
  expect_equal(beta$ResultsTable$Category, c("A", "A", "B"))
  expect_equal(p$Results$PValue, PlotPValueComparisons(saved)$Results$PValue)
  expect_equal(two$pvaltable$p.value, Plot2GroupStats(saved)$pvaltable$p.value)
  expect_equal(z$Results$PValue, PlotZScore(df_Test, TargetVar = "Species", variables = vars_Test)$Results$PValue)
  expect_equal(beta$ResultsTable$Beta, PlotBetaProfile(df_Test, vars_Test, "Petal.Width")$ResultsTable$Beta)
})

test_that("the publication hold retains help without examples", {
  expect_false(any(c("PlotGroupProfiles", "InspectCategoricalSummary") %in% getNamespaceExports("SciDataReportR")))
  expect_false(file.exists(testthat::test_path("..", "..", "vignettes", "ClusteringPhenotyping.qmd")))
})

test_that("multiple age contrasts use one reference count per biomarker", {
  skip_if_not_installed("emmeans")
  df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
  df_All$AgeGroup <- cut(df_All$age, c(-Inf, 60, 65, 70, 75, 80, 85, Inf), right = FALSE)
  ref <- levels(df_All$AgeGroup)[1]
  expect_no_warning(screen <- PlotPairwiseMiningMatrix(df_All, "AgeGroup",
    c("Ferritin", "Insulin"), Referent = ref, adjust_scope = "matrix", star_p = "adjusted"))
  df_Out <- screen$ContinuousAudit
  expect_equal(nrow(df_Out), 12L)
  expected <- numeric(nrow(df_Out))
  for (i in seq_len(nrow(df_Out))) {
    y <- df_All[[df_Out$Variable[i]]]
    g <- df_All$AgeGroup
    fit <- summary(stats::lm(y ~ g))$coefficients
    row <- match(paste0("g", df_Out$Group[i]), rownames(fit))
    x <- stats::na.omit(y[which(g == ref)])
    expect_equal(df_Out$NReferent[i], length(x))
    expect_equal(df_Out$NGroup[i], sum(g == df_Out$Group[i] & !is.na(y), na.rm = TRUE))
    expect_equal(df_Out$SignedEstimatedMeanDifference[i], unname(fit[row, 1]) / stats::sd(x))
    expected[i] <- fit[row, 4]
  }
  expect_equal(df_Out$PValue, expected)
  expect_equal(df_Out$AdjustedPValue, stats::p.adjust(expected, "BH"))
})
