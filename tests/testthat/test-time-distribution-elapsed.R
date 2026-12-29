test_that("elapsed time retains labels and converts explicitly", {
  df_Time <- data.frame(t = seq(0, 84, 7))
  attr(df_Time$t,"label") <- "Days since baseline"
  p <- PlotTimeDistribution(df_Time, "t")
  expect_equal(p$data$Year, as.numeric(df_Time$t))
  expect_equal(p$labels$y, "Days since baseline")
  expect_equal(length(p$layers), 3)
  expect_equal(ggplot2::ggplot_build(p)$data[[2]]$middle, -42)
  h <- PlotTimeDistribution(df_Time, "t", time_unit = "days",
                            display_unit = "weeks", orientation = "horizontal")
  expect_equal(h$data$Year, 0:12)
  expect_equal(h$labels$y, "Time since baseline (weeks)")
  expect_s3_class(h$coordinates, "CoordFlip")
  expect_equal(ggplot2::ggplot_build(h)$data[[2]]$middle, 6)
  expect_equal(PlotTimeDistribution(df_Time,"t",time_unit="years",display_unit="months")$data$Year, 12*(0:12)*7)
  expect_error(PlotTimeDistribution(df_Time,"t",display_unit="days"),"time_unit")
  expect_error(PlotTimeDistribution(df_Time,"t",time_unit="minutes"),"days")
  expect_error(PlotTimeDistribution(df_Time,"t",orientation="diagonal"))
  expect_error(PlotTimeDistribution(df_Time,"absent"),"column")
})
test_that("calendar inputs retain decimal years", {
  for (dates in list(as.Date("2024-01-01")+0:10, as.POSIXct("2024-01-01")+0:10)) {
    df_Date <- data.frame(Date = dates)
    expect_equal(PlotTimeDistribution(df_Date)$data$Year,lubridate::decimal_date(dates))
    expect_error(PlotTimeDistribution(df_Date,time_unit="days"),"numeric")
    expect_equal(suppressWarnings(PlotTimeDistribution(Data=df_Date))$data$Year,lubridate::decimal_date(dates))
  }
})
