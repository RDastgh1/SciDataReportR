test_that("deprecated Z-score plot names preserve estimates and the plot", {
  withr::local_options(list(lifecycle_verbosity = "warning"))
  df_Data <- data.frame(group = factor(rep(c("A", "B"), each = 10)), x = 1:20, y = sin(1:20))
  current <- PlotZScore(df_Data, "group", c("x", "y"))
  expect_warning(previous <- ZScore_Plot(df_Data, "group", c("x", "y")), "PlotZScore")
  expect_warning(original <- CreateZScorePlot(df_Data, "group", c("x", "y")), "PlotZScore")
  for (plot in list(previous, original)) {
    expect_equal(plot$data, current$data)
    expect_equal(plot$Results, current$Results)
  }
})

test_that("Z-score comparisons use outcome-specific groups and align annotations", {
  df_Test <- data.frame(g = factor(c(rep(LETTERS[1:3], c(2, 6, 5)), NA)),
                        x = c(-10, 20, 1:11, 10000),
                        y = c(1:8, rep(NA, 5), 10000))
  names_y <- c("Marker X", "Marker Y")
  attr(df_Test$x, "label") <- names_y[1]
  attr(df_Test$y, "label") <- names_y[2]
  plot <- PlotZScore(df_Test, "g", c("x", "y"), c("B", "A"))
  expected <- c(stats::oneway.test(unclass(x ~ g), data = df_Test)$p.value,
                stats::t.test(1:2, 3:8)$p.value)
  expect_equal(plot$Results$PValue, expected)
  expect_equal(plot$Results$N, c(13, 8))
  expect_equal(plot$Results$PValueFDR, stats::p.adjust(expected, "BH"))
  expect_equal(plot$data$n, c(2, 6, 2, 6, 5))
  expect_equal(plot$data$mean[1], mean(scale(1:8)[1:2]))
  df_Marks <- attr(plot, "comparison")$PValueTable
  expect_equal(as.character(df_Marks$Label), rev(names_y))
  expect_equal(df_Marks$Category, c("A", "B"))
  expect_equal(df_Marks$p, rev(expected))
  expect_equal(df_Marks$FDRline[1], 1.6)
  expect_silent(ggplot2::ggplot_build(plot))
  rank_plot <- PlotZScore(df_Test, "g", c("x", "y"), Parametric = FALSE)
  expect_equal(rank_plot$Results$PValue,
               c(stats::kruskal.test(x ~ g, data = df_Test)$p.value,
                 stats::wilcox.test(1:2, 3:8)$p.value))
})

test_that("Z-score tests respect factor order and retain failed outcomes", {
  df_Test <- data.frame(g = factor(rep(c("B", "A"), c(4, 9)), levels = c("B", "A")),
                        y = c(-5, 1, 2, 3, 4:12), constant = 1,
                        sparse = c(1, NA, NA, NA, 4:12), empty = NA_real_)
  expect_warning(plot <- PlotZScore(df_Test, "g", names(df_Test)[-1], alternative = "greater"),
                         "Constant outcome")
  expect_equal(plot$Results$PValue[1], stats::t.test(4:12, c(-5, 1, 2, 3), alternative = "greater")$p.value)
  expect_equal(plot$Results$Status, c("ok", rep("failed", 3)))
  expect_true(all(nzchar(plot$Results$Reason[-1])))
  expect_equal(plot$Results$N, c(13, 13, 10, 0))
  expect_equal(plot$data$n[plot$data$variable == "sparse"], c(1, 9))
})

test_that("Z-score tooltips stay aligned with group estimates after sorting", {
  df_Study <- data.frame(group = rep(c("A", "B"), each = 10), x = 1:20, y = c(NA, 2:20))
  plot <- PlotZScore(df_Study, "group", c("x", "y"), c("Second", "First"))
  df_Points <- plot$data
  expect_equal(as.character(df_Points$variable[1]), "y")
  expect_match(df_Points$Text[1], "N: 9<br>Mean Z-score:", fixed = TRUE)
  expect_match(df_Points$Text[1], paste0("SE: ", signif(sd(scale(2:20)[1:9]) / 3, 3)), fixed = TRUE)
  expect_match(df_Points$Text[1], "Category: First", fixed = TRUE)
  expect_match(df_Points$Text[3], "Category: Second", fixed = TRUE)
  expect_false(any(grepl("p-value: 0<br>", df_Points$Text, fixed = TRUE)))
})

test_that("PlotZScore marks raw and BH significance with the same star in different colors", {
  df_Test <- data.frame(
    group = factor(rep(c("A", "B"), each = 10)),
    both = 1:20, raw_only = c(1:10, 4:13), neither = rep(1:10, 2)
  )
  vars_Test <- c("both", "raw_only", "neither")
  plot <- PlotZScore(df_Test, "group", vars_Test, sort = FALSE)
  layers <- ggplot2::ggplot_build(plot)$data
  raw <- layers[[3]]
  adjusted <- layers[[4]]
  expect_true(all(raw$shape == 8 & raw$colour == "#0066FF"))
  expect_true(all(adjusted$shape == 8 & adjusted$colour == "#00CC44"))
  expect_equal(raw$y, c(1.5, 1.5, NA))
  expect_equal(adjusted$y, c(1.6, NA, NA))

  fdr <- PlotZScore(df_Test, "group", vars_Test, PVar = "PValueFDR", sort = FALSE)
  layers <- ggplot2::ggplot_build(fdr)$data
  expect_false(any(vapply(layers, function(layer) "#0066FF" %in% layer$colour, logical(1))))
  expect_equal(layers[[3]]$colour, adjusted$colour)
  expect_equal(layers[[3]]$shape, adjusted$shape)
  expect_equal(layers[[3]]$y, adjusted$y)
})
test_that("PlotZScore suppresses the generic x title independently of the tick labels", {
  df_Test <- data.frame(group = rep(c("A", "B"), each = 4), marker = c(1:4, 3:6))
  for (hide in c(TRUE, FALSE)) {
    plot <- PlotZScore(df_Test, "group", "marker", RemoveXAxisLabels = hide)
    expect_null(ggplot2::get_labs(plot)$x)
    expect_identical(inherits(plot$theme$axis.text.x, "element_blank"), hide)
  }
})
