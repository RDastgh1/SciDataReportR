test_that("percentile changes link both records to one interval without changing detection", {
  skip_if_not_installed("digest")
  df_Visits <- RevalueData(SimulatedLongitudinalData, SimulatedLongitudinalVariableTypes)$RevaluedData
  fit <- Anomaly_DetectLongitudinal(df_Visits, "Score_A", "ID", "DaysSinceBaseline",
                                   methods = "change")
  expect_equal(sum(fit$Results$Flag, na.rm = TRUE), 14)
  queue <- Anomaly_CreateReviewQueue(fit)
  ev <- queue$Evidence
  expect_equal(sum(ev$Flag), 7)
  expect_equal(sum(!ev$Flag), 5)
  expect_true(all(ev$Kind == "interval" & ev$Variable == "Score_A"))
  expect_false(anyDuplicated(ev$IssueID) > 0L)
  expect_setequal(c(ev$SourceRow[ev$Flag], ev$OtherRow[ev$Flag]),
                  fit$Results$.Row[fit$Results$Flag %in% TRUE])
  expect_true(all(is.na(fit$IntervalResults$Flag)))
  display <- ScidrReviewNarratives(queue)
  why <- display$Evidence$WhyFlagged
  expect_true(any(grepl("66 .* 48 over 64 days", why)))
  expect_equal(sum(startsWith(why, "Ranked candidate.")), 5)
  expect_false(any(grepl("NA .* NA|unavailable input", why)))
  expect_equal(ScidrReviewVariableSummary(queue, display)$Table$AffectedRecords, 24)
  expect_length(ScidrAnomalyRasterData(queue, display, names(queue$Sources)[1])$cells, 12)
  flags <- Anomaly_CreateReviewQueue(fit, include_ranked = FALSE)
  expect_setequal(flags$Issues$IssueID, ev$IssueID[ev$Flag])
  # Historical record-only queues lack the raw endpoints.
  queue$Evidence$OtherObserved <- NA_character_
  expect_true(all(grepl("lacks interval details", ScidrReviewNarratives(queue)$Evidence$WhyFlagged)))
})

test_that("overlapping maxima retain all tied intervals and exclude weaker edges", {
  skip_if_not_installed("digest")
  df_Visits <- expand.grid(Time = 0:3, ID = 1:12)
  set.seed(24)
  df_Visits$value <- rnorm(nrow(df_Visits))
  df_Visits$value[1:4] <- c(1, 100, 1, 1)
  fit <- Anomaly_DetectLongitudinal(df_Visits, "value", "ID", "Time", methods = "change")
  edges <- fit$IntervalResults
  edges$Score[1:3] <- c(12,12,1)
  fit$IntervalResults <- edges
  fit$Results$Score[1:3] <- 12
  fit$Results$Flag <- fit$Results$.Row %in% 1:3
  ev <- Anomaly_CreateReviewQueue(fit, include_ranked = FALSE)$Evidence
  expect_setequal(ev$SourceRow, 2:3)
  expect_setequal(ev$OtherRow, 1:2)
})
