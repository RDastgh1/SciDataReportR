test_that("swimmer axes recognize elapsed days and respect explicit units", {
  df_Visits <- data.frame(ID = rep(c("A", "B"), each = 3), Visit = rep(0:2, 2))
  for (field in c("Day", "DaysSinceBaseline", "days_since_enrollment", "StudyDay", "FollowUpDays")) {
    df_Visits[[field]] <- df_Visits$Visit * 7
    p <- PlotTimeSwimmer(df_Visits, "ID", field)
    expect_identical(p$labels$x, "Time from first visit (days)")
  }
  for (field in c("Visit", "Weekday", "DayOfMonth")) {
    df_Visits[[field]] <- df_Visits$Visit
    expect_identical(PlotTimeSwimmer(df_Visits, "ID", field)$labels$x,
                     "Time from first visit (visits)")
  }
  df_Visits$VisitDate <- as.Date("2020-01-01") + df_Visits$Visit
  expect_identical(PlotTimeSwimmer(df_Visits, "ID", "VisitDate")$labels$x,
                   "Time from first visit (days)")
  p <- PlotTimeSwimmer(df_Visits, "ID", "DaysSinceBaseline", time_unit = "weeks")
  expect_identical(p$labels$x, "Time from first visit (weeks)")
  expect_equal(max(ggplot2::ggplot_build(p)$data[[1]]$xend), 2)
})

test_that("spider chart legend is below the spokes unless faceted", {
  vars_Measures <- names(iris)[1:4]
  p <- PlotSpiderChart(iris, vars_Measures, group_var = "Species")
  expect_identical(p$theme$legend.position, "bottom")
  expect_silent(ggplot2::ggplotGrob(p))
  p <- PlotSpiderChart(iris, vars_Measures, group_var = "Species", Facet = TRUE)
  expect_identical(p$theme$legend.position, "none")
})

test_that("interactive profile charts center the legend below the plot", {
  skip_if_not_installed("plotly")
  p <- PlotSpiderChart(iris, names(iris)[1:4], group_var = "Species", interactive = TRUE)
  legend <- plotly::plotly_build(p)$x$layout$legend
  expect_identical(legend$orientation, "h")
  expect_lt(legend$y, 0)
  expect_equal(legend$x, 0.5)
})
