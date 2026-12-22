test_that("two-visit changes preserve direction and audit participant exclusions", {
  df_Data <- data.frame(id = rep(1:9, each = 2), visit = rep(c("pre", "post"), 9),
    group = rep(rep(c("A", "B", "A"), c(4, 4, 1)), each = 2),
    marker = c(rbind(rep(0, 9), c(1, 2, 3, 4, 3, 4, 5, 6, 1))))
  df_Data$group[18] <- "B"
  df_Data$marker[4] <- NA
  result <- CompareTwoVisitChanges(df_Data, "id", "visit", "group", "marker", "pre", "post", "A", "B")
  expect_equal(result$Audit$InconsistentGroupIDs, "9")
  expect_equal(result$Audit$FeatureMissingness$MissingFollowup, 1)
  expect_equal(result$Audit$EligibleParticipantPairs, 8)
  df_Changes <- result$Changes
  direct <- t.test(df_Changes$marker[df_Changes$group == "B"], df_Changes$marker[df_Changes$group == "A"])
  expect_equal(result$Results$PValue, direct$p.value)
  expect_equal(result$Results$Estimate, unname(direct$estimate[1] - direct$estimate[2]))
  expect_error(CompareTwoVisitChanges(rbind(df_Data, df_Data[1, ]), "id", "visit", "group", "marker", "pre", "post", "A", "B"), "Duplicate")
})

test_that("two-visit audit retains incomplete and missing participant IDs", {
  df_Data <- data.frame(id = c("1", "1", "2", "2", "3", "4", NA),
    visit = c("pre", "post", "pre", "post", "pre", "post", "pre"),
    group = c("A", "A", "B", "B", "A", "B", "A"), marker = c(1, 2, 2, 4, 3, 6, 8))
  result <- CompareTwoVisitChanges(df_Data, "id", "visit", "group", "marker", "pre", "post", "A", "B")
  expect_equal(result$Audit$MissingIDRows, 1)
  expect_equal(result$Audit$BaselineOnlyIDs, "3")
  expect_equal(result$Audit$FollowupOnlyIDs, "4")
  expect_equal(result$Results$Status, "untestable")
})
