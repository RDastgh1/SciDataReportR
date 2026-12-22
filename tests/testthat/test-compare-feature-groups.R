test_that("ordinary feature tests match direct t tests and record failures", {
  df_Data <- data.frame(group = rep(c("control", "case"), each = 5),
    marker = c(1, 2, 3, 4, NA, 4, 5, 6, 7, 8),
    missing = c(NA, NA, NA, NA, NA, 2, 3, 4, 5, 6))
  attr(df_Data$marker, "label") <- "Marker label"
  for (var_equal in c(FALSE, TRUE)) {
    result <- CompareFeatureGroups(df_Data, c("marker", "missing"), "group", "control", "case", var_equal = var_equal)
    fit <- t.test(df_Data$marker[df_Data$group == "case"], df_Data$marker[df_Data$group == "control"], var.equal = var_equal)
    expect_equal(result$Results$Estimate[1], unname(diff(rev(fit$estimate))))
    expect_equal(result$Results$PValue[1], fit$p.value)
    expect_equal(result$Results$ConfLow[1], unname(fit$conf.int[1]))
    expect_equal(result$Results$PValueAdjusted[1], p.adjust(fit$p.value, "BH", n = 2))
    expect_equal(result$Results$Status[2], "untestable")
    expect_equal(result$Results$FeatureLabel[1], "Marker label")
    reverse <- CompareFeatureGroups(df_Data, "marker", "group", "case", "control", var_equal = var_equal)
    expect_equal(reverse$Results$Estimate, -result$Results$Estimate[1])
  }
  valid <- CompareFeatureGroups(df_Data, c("marker", "missing"), "group", "control", "case", family = "valid")
  expect_equal(valid$Results$PValueAdjusted[1], valid$Results$PValue[1])
  boundary <- CompareFeatureGroups(df_Data, "marker", "group", "control", "case", p_threshold = valid$Results$PValue[1], inclusive = TRUE)
  expect_true(boundary$Results$Selected[1])
})
