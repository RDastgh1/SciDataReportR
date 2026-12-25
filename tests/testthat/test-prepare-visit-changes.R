test_that("two-visit changes preserve direction and audit participant exclusions", {
  df_Data <- data.frame(id = rep(1:9, each = 2), visit = rep(c("pre", "post"), 9),
    group = rep(rep(c("A", "B", "A"), c(4, 4, 1)), each = 2),
    marker = c(rbind(rep(0, 9), c(1, 2, 3, 4, 3, 4, 5, 6, 1))))
  df_Data$group[18] <- "B"
  df_Data$marker[4] <- NA
  paired <- PrepareVisitChanges(df_Data, "id", "visit", "group", "marker", "pre", "post")
  expect_named(paired, c("Changes", "Audit", "Metadata"))
  expect_equal(paired$Audit$InconsistentGroupIDs, "9")
  expect_equal(paired$Audit$FeatureMissingness$MissingFollowup, 1)
  expect_equal(paired$Audit$EligibleParticipantPairs, 8)
  expect_equal(as.numeric(paired$Changes$marker), c(1, NA, 3, 4, 3, 4, 5, 6))
  expect_error(PrepareVisitChanges(rbind(df_Data, df_Data[1, ]), "id", "visit", "group", "marker", "pre", "post"), "Duplicate")
})

test_that("two-visit audit retains incomplete and missing participant IDs", {
  df_Data <- data.frame(id = c("1", "1", "2", "2", "3", "4", NA),
    visit = c("pre", "post", "pre", "post", "pre", "post", "pre"),
    group = c("A", "A", "B", "B", "A", "B", "A"), marker = c(1, 2, 2, 4, 3, 6, 8))
  result <- PrepareVisitChanges(df_Data, "id", "visit", "group", "marker", "pre", "post")
  expect_equal(result$Audit$MissingIDRows, 1)
  expect_equal(result$Audit$BaselineOnlyIDs, "3")
  expect_equal(result$Audit$FollowupOnlyIDs, "4")
  expect_equal(as.numeric(result$Changes$marker), c(1, 2))
})
