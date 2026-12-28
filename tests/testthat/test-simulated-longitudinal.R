test_that("simulated visits have consistent keys, dates and follow-up", {
  df_Visits <- SimulatedLongitudinalData
  expect_equal(dim(df_Visits), c(1312L, 44L))
  expect_false(anyNA(df_Visits[c("ID", "Visit", "VisitDate", "DaysSinceBaseline", "Dropout")]))
  expect_identical(anyDuplicated(df_Visits[c("ID", "Visit")]), 0L)
  expect_equal(sort(unique(df_Visits$Visit)), c(0, 3, 6, 12, 18))
  histories <- split(df_Visits, df_Visits$ID)
  expect_length(histories, 300)
  valid <- vapply(histories, function(df_Person) {
    df_Person$Visit[1] == 0 &&
      all(diff(df_Person$Visit) > 0) &&
      all(diff(df_Person$DaysSinceBaseline) > 0) &&
      all(df_Person$VisitDate == df_Person$VisitDate[1] + df_Person$DaysSinceBaseline) &&
      length(unique(df_Person$Group)) == 1 &&
      length(unique(df_Person$Site)) == 1 &&
      all(df_Person$Dropout == (df_Person$Visit == max(df_Person$Visit) & df_Person$Visit < 18))
  }, logical(1))
  expect_true(all(valid))
  expect_true(any(df_Visits$Dropout == 1))
  expect_true(any(vapply(histories, function(df_Person) {
    18 %in% df_Person$Visit && nrow(df_Person) < 5
  }, logical(1))))
  expect_true(anyNA(df_Visits$Score_A))
})

test_that("the longitudinal codebook covers and recodes every variable", {
  df_Raw <- SimulatedLongitudinalData
  df_Codebook <- SimulatedLongitudinalVariableTypes
  expect_identical(df_Codebook$Variable, names(df_Raw))
  expect_false(anyNA(df_Codebook[c("Label", "Category", "Type")]))
  result <- RevalueData(df_Raw, df_Codebook)
  expect_equal(nrow(result$errors), 0)
  df_All <- result$RevaluedData
  expect_identical(is.na(df_All), is.na(df_Raw))
  expect_identical(unname(vapply(df_All, attr, character(1), which = "label")), df_Codebook$Label)
  expect_s3_class(df_All$VisitDate, "Date")
  expect_true(is.ordered(df_All$Visit))
  expect_equal(sum(df_All$Visit == "Baseline"), 300)
  expect_identical(levels(df_All$Symptom_A), c("No", "Yes"))
  expect_true(is.ordered(df_All$Severity_A))
  expect_identical(levels(df_All$Severity_A), c("None", "Low", "Moderate", "High"))
})

test_that("every simulated symptom decodes to both binary levels at baseline", {
  df_All <- RevalueData(SimulatedLongitudinalData, SimulatedLongitudinalVariableTypes)$RevaluedData
  vars_Symptoms <- paste0("Symptom_", LETTERS[1:17])
  df_Base <- df_All[df_All$Visit == "Baseline", vars_Symptoms]
  expect_true(all(vapply(df_Base, function(x) {
    identical(levels(x), c("No", "Yes")) && all(table(x) > 0)
  }, logical(1))))
})
