InterpolationFixture <- function() {
  df_Data <- data.frame(
    ID = rep(c("B", "A"), each = 4),
    Month = rep(c(0, 4, 8, 12), 2),
    Marker = c(1, 2, 4, 5, 8, 6, 3, 1),
    Sparse = c(NA, 4, NA, 12, NA, NA, NA, NA)
  )
  attr(df_Data$Marker, "label") <- "Metabolite concentration"
  df_Data
}

test_that("default output is keyed, labelled, ordered and does not modify input", {
  df_Data <- InterpolationFixture()
  original <- df_Data
  result <- InterpolateLongitudinalData(df_Data, "ID", "Month", c("Marker", "Sparse"), plots = FALSE)
  expect_named(result, c("InterpolatedData", "Diagnostics", "VariableSummary", "Metadata", "Plots"))
  expect_identical(df_Data, original)
  expect_equal(result$InterpolatedData$ID, rep(c("B", "A"), each = 3))
  expect_equal(result$InterpolatedData$TargetTime, rep(c(3, 6, 9), 2))
  expect_equal(nrow(result$Diagnostics), 12)
  expect_equal(result$Diagnostics$Variable, rep(c("Marker", "Sparse"), 6))
  expect_equal(result$Metadata$Method, "monoH.FC")
  expect_equal(result$Metadata$Referent, 0)
  expect_equal(attr(result$InterpolatedData$Marker, "label"), "Metabolite concentration")
  expect_equal(result$Metadata$Labels[["Sparse"]], "Sparse")
  expect_length(result$Plots, 0)
  expect_equal(result$VariableSummary$NParticipants, rep(2, 6))
  expect_equal(with(result$VariableSummary, PctObserved + PctInterpolated + PctMissing), rep(100, 6))
  result2 <- InterpolateLongitudinalData(df_Data[c(4, 2, 1, 3, 8, 6, 5, 7), ], "ID", "Month",
    "Marker", target_times = c(9, -2, 0, 6), plots = FALSE)
  expect_equal(result2$InterpolatedData$TargetTime, rep(c(9, -2, 0, 6), 2))
  expect_equal(result2$InterpolatedData$Marker[c(1, 4, 5, 8)], result$InterpolatedData$Marker[c(3, 2, 6, 5)], ignore_attr = TRUE)
})

test_that("estimates agree with R for every method on irregular monotone data", {
  df_Data <- data.frame(ID = 1, Time = c(-4, 0, 2, 7, 15), x = c(2, 3, 3.5, 7, 10))
  targets <- c(-2, 1, 4, 9)
  for (method in c("monoH.FC", "natural", "fmm", "linear")) {
    result <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", targets,
      method = method, overshoot_action = "flag", plots = FALSE)
    expected <- if (method == "linear") stats::approx(df_Data$Time, df_Data$x, xout = targets)$y else
      stats::splinefun(df_Data$Time, df_Data$x, method = method)(targets)
    expect_equal(as.numeric(result$InterpolatedData$x), expected, tolerance = 1e-12)
    single <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", targets[2],
      method = method, overshoot_action = "flag", plots = FALSE)
    expect_equal(as.numeric(single$InterpolatedData$x), expected[2])
  }
})

test_that("exact values, linear two-point fallback, and support rules are explicit", {
  df_Data <- data.frame(ID = c("A", "A", "B", "B", "C", "D"),
    Time = c(0, 12, 0, 12, NA, 0), x = c(0, 24, 5, NA, 3, NA))
  result <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", c(0, 3, 15), plots = FALSE)
  expect_equal(as.numeric(result$InterpolatedData$x[1:3]), c(0, 6, NA))
  expect_equal(result$Diagnostics$Method[1:2], c("observed", "linear"))
  expect_equal(result$Diagnostics$Reason[c(3, 5, 7, 10)],
    c("outside_range", "insufficient_observations", "no_observations", "no_observations"))
  expect_equal(result$Metadata$MissingTimeRows, 1)
  expect_equal(nrow(result$InterpolatedData), 12)
  limited <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", c(0, 3, 6), max_gap = 12,
    max_distance = 6, plots = FALSE)
  expect_equal(as.numeric(limited$InterpolatedData$x[1:3]), c(0, NA, 12))
  expect_equal(limited$Diagnostics$Reason[2], "max_distance")
  limited <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", c(0, 3), max_gap = 11, plots = FALSE)
  expect_equal(limited$Diagnostics$Status[1], "observed")
  expect_equal(limited$Diagnostics$Reason[2], "max_gap")
})

test_that("visit proximity differs from variable support and resolves ties earlier", {
  df_Data <- data.frame(ID = "A", Time = c(12, 0, 6), x = c(12, 0, NA))
  result <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", c(6, 3), plots = FALSE)
  expect_equal(result$InterpolatedData$VisitTimeDiff, c(0, 3))
  expect_equal(result$InterpolatedData$ClosestVisitTime, c(6, 0))
  expect_equal(result$Diagnostics$ClosestObservationTime, c(0, 0))
  expect_equal(result$Diagnostics$ObservationTimeDiff, c(6, 3))
  expect_equal(result$Diagnostics$Gap, c(12, 12))
})

test_that("duplicates require an explicit policy and are audited", {
  df_Data <- data.frame(ID = "A", Time = c(0, 0, 0, 12), x = c(0, 3, 9, 24), y = c(NA, NA, NA, 1))
  expect_error(InterpolateLongitudinalData(df_Data, "ID", "Time", "x"), "Duplicate")
  for (policy in c("mean", "median")) {
    result <- InterpolateLongitudinalData(df_Data, "ID", "Time", c("x", "y"), c(0, 6),
      duplicate_times = policy, plots = FALSE)
    baseline <- if (policy == "mean") 4 else 3
    expect_equal(as.numeric(result$InterpolatedData$x), c(baseline, (baseline + 24) / 2))
    expect_equal(result$Metadata$DuplicateAudit$NRows, 3)
    expect_equal(result$Metadata$DuplicateAudit$NVariablesAffected, 1)
    expect_equal(result$Metadata$DuplicateVariables, "x")
    expect_true(all(is.na(result$InterpolatedData$y)))
  }
})

test_that("monotone bounds hold and turning-point excursions are detected analytically", {
  for (values in list(c(0, 1, 2, 8), c(8, 2, 1, 0), c(1, 1, 1, 1))) {
    df_Data <- data.frame(ID = "A", Time = c(0, 2, 5, 12), x = values)
    result <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", seq(0, 12, length.out = 73), plots = FALSE)
    expect_false(any(result$Diagnostics$LocalBoundsViolation))
    expect_false(anyNA(result$InterpolatedData$x))
  }
  # R's FC implementation can overshoot on nonmonotone data. At t=6 the
  # estimate itself is in range, but the segment has an interior maximum >20.
  df_Data <- data.frame(ID = "A", Time = c(0, 4, 8, 12), x = c(10, 20, 12, 15))
  result <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", 6, plots = FALSE)
  expect_true(result$Diagnostics$LocalBoundsViolation)
  expect_gt(result$Diagnostics$SegmentMaximum, 20)
  expect_true(is.na(result$InterpolatedData$x))
  expect_equal(result$Diagnostics$Reason, "bounds_violation")
  result <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", 6, overshoot_action = "flag", plots = FALSE)
  expect_equal(as.numeric(result$InterpolatedData$x), stats::splinefun(df_Data$Time, df_Data$x, method = "monoH.FC")(6))
  for (scale in c(1, 1e-12, 1e12)) {
    df_Scaled <- df_Data
    df_Scaled$x <- df_Scaled$x * scale
    result <- InterpolateLongitudinalData(df_Scaled, "ID", "Time", "x", 8.2, overshoot_action = "clamp", plots = FALSE)
    expect_true(result$Diagnostics$LocalBoundsViolation)
    expect_equal(as.numeric(result$InterpolatedData$x) / scale, 12)
    expect_true(result$Diagnostics$Adjustment > 0)
  }
})

test_that("variable bounds flag observations and implement all estimate policies", {
  df_Data <- data.frame(ID = "A", Time = c(0, 12), x = c(-2, 10))
  df_Bounds <- data.frame(Variable = "x", Lower = 0, Upper = 3)
  result <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", c(0, 6), bounds = df_Bounds, plots = FALSE)
  expect_equal(as.numeric(result$InterpolatedData$x), c(-2, NA))
  expect_equal(result$Diagnostics$Status, c("observed", "missing"))
  expect_true(all(result$Diagnostics$VariableBoundsViolation))
  expect_equal(result$Diagnostics$RawEstimate, c(-2, 4))
  for (action in c("flag", "clamp")) {
    result <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", 6, bounds = df_Bounds,
      overshoot_action = action, plots = FALSE)
    expect_equal(as.numeric(result$InterpolatedData$x), if (action == "flag") 4 else 3)
  }
  df_Bounds$Lower <- 20
  df_Bounds$Upper <- 30
  result <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", 6, bounds = df_Bounds,
    overshoot_action = "clamp", plots = FALSE)
  expect_equal(result$Diagnostics$Reason, "incompatible_bounds")
  # A large upper bound must not hide a negative concentration at the lower bound.
  df_Bounds$Lower <- 0
  df_Bounds$Upper <- 1e9
  result <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", 0, bounds = df_Bounds, plots = FALSE)
  expect_true(result$Diagnostics$VariableBoundsViolation)
})

test_that("cubic extrema agree with a dense independent evaluation", {
  df_Data <- data.frame(ID = "A", Time = c(0, 4, 8, 12), x = c(10, 20, 12, 15))
  for (method in c("monoH.FC", "natural", "fmm")) {
    result <- InterpolateLongitudinalData(df_Data, "ID", "Time", "x", c(2, 6, 10),
      method = method, overshoot_action = "flag", plots = FALSE)
    Fit <- stats::splinefun(df_Data$Time, df_Data$x, method = method)
    for (j in 1:3) {
      values <- Fit(seq(df_Data$Time[j], df_Data$Time[j + 1L], length.out = 10001))
      expect_equal(result$Diagnostics$SegmentMinimum[j], min(values), tolerance = 1e-7)
      expect_equal(result$Diagnostics$SegmentMaximum[j], max(values), tolerance = 1e-7)
    }
  }
})

test_that("ID types and duplicate audit keys are preserved", {
  for (ids in list(c(2, 2, 1, 1), factor(c("B", "B", "A", "A"), levels = c("A", "B")))) {
    df_Data <- data.frame(Time = ids, Visit = rep(c(0, 12), 2), x = seq_len(4))
    result <- InterpolateLongitudinalData(df_Data, "Time", "Visit", "x", 6, plots = FALSE)
    expect_identical(result$InterpolatedData$Time, unique(ids))
    df_Data <- rbind(df_Data, df_Data[1, ])
    result <- InterpolateLongitudinalData(df_Data, "Time", "Visit", "x", 6,
      duplicate_times = "mean", plots = FALSE)
    expect_named(result$Metadata$DuplicateAudit, c("Time", "Visit", "NRows", "NVariablesAffected"))
    expect_identical(result$Metadata$DuplicateAudit$Time, ids[1])
  }
})

test_that("QC plots build with empty support and requested pages only", {
  df_Data <- InterpolationFixture()
  result <- InterpolateLongitudinalData(df_Data, "ID", "Month", c("Marker", "Sparse"))
  expect_length(result$Plots$Trajectories, 0)
  for (plot in result$Plots[1:4]) expect_silent(ggplot2::ggplotGrob(plot))
  result <- InterpolateLongitudinalData(df_Data, "ID", "Month", c("Marker", "Sparse"),
    plot_variables = c("Marker", "Sparse"), plot_participants = c("B", "A"), max_gap = 2)
  expect_length(result$Plots$Trajectories, 1)
  expect_silent(ggplot2::ggplotGrob(result$Plots$Trajectories[[1]]))
  expect_equal(nrow(result$Plots$Trajectories[[1]]$layers[[2]]$data), 0)
  df_Data$Marker <- df_Data$Sparse <- NA_real_
  result <- InterpolateLongitudinalData(df_Data, "ID", "Month", c("Marker", "Sparse"),
    plot_variables = "Sparse", plot_participants = "A")
  for (plot in result$Plots[1:4]) expect_silent(ggplot2::ggplotGrob(plot))
  expect_silent(ggplot2::ggplotGrob(result$Plots$Trajectories[[1]]))
  df_Data$Month <- NA_real_
  result <- InterpolateLongitudinalData(df_Data, "ID", "Month", "Marker")
  expect_true(all(is.na(result$InterpolatedData$ClosestVisitTime)))
  expect_equal(result$Metadata$MissingTimeRows, nrow(df_Data))
})

test_that("hundreds of variables stay summarized and trajectory pages are bounded", {
  df_Data <- data.frame(ID = rep(c("A", "B"), each = 4), Time = rep(c(0, 4, 8, 12), 2))
  vars_toInterpolate <- paste0("Metabolite", seq_len(200))
  for (variable in vars_toInterpolate) df_Data[[variable]] <- seq_len(8)
  result <- InterpolateLongitudinalData(df_Data, "ID", "Time", vars_toInterpolate,
    plot_variables = vars_toInterpolate[1:4], plot_participants = c("A", "B"))
  expect_equal(dim(result$InterpolatedData), c(6, 204))
  expect_equal(nrow(result$Diagnostics), 1200)
  expect_equal(nrow(result$VariableSummary), 600)
  expect_length(result$Plots$Trajectories, 2)
  for (plot in result$Plots$Trajectories) {
    expect_lte(nrow(ggplot2::ggplot_build(plot)$layout$layout), 6)
  }
})

test_that("invalid inputs fail with useful messages", {
  df_Data <- InterpolationFixture()
  Run <- function(data = df_Data, ...) InterpolateLongitudinalData(data, "ID", "Month", "Marker", plots = FALSE, ...)
  expect_error(Run(target_times = c(3, 3)), "target_times")
  expect_error(Run(target_times = Inf), "target_times")
  expect_error(Run(max_gap = 0), "max_gap")
  expect_error(Run(max_distance = -1), "max_distance")
  expect_error(Run(time_unit = ""), "time_unit")
  expect_error(Run(plot_variables = "absent"), "plot_variables")
  expect_error(Run(plot_participants = "absent"), "plot_participants")
  df_Bad <- df_Data
  df_Bad$ID[1] <- NA
  expect_error(Run(df_Bad), "IDs")
  df_Bad$ID[1] <- " "
  expect_error(Run(df_Bad), "IDs")
  df_Bad <- df_Data
  df_Bad$Marker[1] <- Inf
  expect_error(Run(df_Bad), "nonfinite")
  df_Bad <- df_Data
  df_Bad$Month[1] <- Inf
  expect_error(Run(df_Bad), "nonfinite")
  df_Bad <- df_Data
  df_Bad$Marker <- factor(df_Bad$Marker)
  expect_error(Run(df_Bad), "numeric")
  df_Bad <- df_Data
  df_Bad$ID <- I(matrix(rep("A", 16), ncol = 2))
  expect_error(Run(df_Bad), "IDs")
  df_Bad <- df_Data
  df_Bad$Month <- as.Date("2020-01-01") + df_Bad$Month
  expect_error(Run(df_Bad), "numeric")
  expect_error(Run(df_Data[0, ]), "nonempty")
  expect_error(InterpolateLongitudinalData(df_Data, "ID", "Month", c("Marker", "Marker")), "uniquely")
  df_Bad <- df_Data
  names(df_Bad)[1] <- "Status"
  expect_error(InterpolateLongitudinalData(df_Bad, "Status", "Month", "Marker"), "reserved")
  expect_error(Run(bounds = data.frame(Variable = "Marker", Lower = 4, Upper = 1)), "bounds")
})
