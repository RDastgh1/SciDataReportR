test_that("Merge_SummaryTable binds Merge_SafeMerge logs", {
  baseline <- data.frame(id = 1:4, age = c(50, 61, 45, 58))
  labs_clean <- data.frame(id = 1:4, glucose = c(90, 110, 100, 95))
  labs_duplicated <- data.frame(id = c(1, 2, 2), platelet = c(200, 180, 185))

  m1 <- Merge_SafeMerge(baseline, labs_clean, by = "id", name = "Clean merge")
  m2 <- Merge_SafeMerge(baseline, labs_duplicated, by = "id", name = "Duplicated merge")

  combined <- Merge_SummaryTable(list(m1$log, m2$log))

  expect_s3_class(combined, "tbl_df")
  expect_equal(nrow(combined), 2)
  expect_equal(combined$Merge, c("Clean merge", "Duplicated merge"))
  expect_equal(combined$Status, c("PASS", "FAIL"))
})

test_that("Merge_SummaryTable filters to flagged merges", {
  baseline <- data.frame(id = 1:4, age = c(50, 61, 45, 58))
  labs_clean <- data.frame(id = 1:4, glucose = c(90, 110, 100, 95))
  labs_duplicated <- data.frame(id = c(1, 2, 2), platelet = c(200, 180, 185))

  m1 <- Merge_SafeMerge(baseline, labs_clean, by = "id", name = "Clean merge")
  m2 <- Merge_SafeMerge(baseline, labs_duplicated, by = "id", name = "Duplicated merge")

  flagged <- Merge_SummaryTable(list(m1$log, m2$log), flagged_only = TRUE)

  expect_equal(nrow(flagged), 1)
  expect_equal(flagged$Merge, "Duplicated merge")

  # Full Merge_SafeMerge results are also accepted
  flagged_from_results <- Merge_SummaryTable(list(m1, m2), flagged_only = TRUE)
  expect_identical(flagged, flagged_from_results)
})

test_that("Merge_SummaryTable rejects invalid input", {
  expect_error(Merge_SummaryTable(list()), "non-empty list")
  expect_error(Merge_SummaryTable(list(1)), "log tibble")
})
