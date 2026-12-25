test_that("the starter workflow creates folders, inspects files and preserves edited templates", {
  skip_if_not_installed("readr")
  folder <- withr::local_tempdir()
  suppressMessages(CreateProjectFolders(folder))
  expect_true(all(dir.exists(file.path(folder, c("Data/Raw", "Data/Clean", "Reports", "Scripts")))))
  fn_Script <- file.path(folder, "Scripts", "start.R")
  fn_Report <- file.path(folder, "Reports", "EDA.qmd")
  suppressMessages(use_GetStartedScript(fn_Script))
  suppressMessages(use_EDATemplate(fn_Report))
  expect_true(any(grepl("VariableTypes.csv", readLines(fn_Script), fixed = TRUE)))
  expect_true(any(grepl("VariableTypes.csv", readLines(fn_Report), fixed = TRUE)))
  expect_error(use_EDATemplate(fn_Report), "already exists")
  fn_Book <- file.path(folder, "Data", "Clean", "VariableTypes.csv")
  df_Book <- Codebook_CreateTemplate(iris, fn_Book)
  expect_identical(df_Book$Variable, names(iris))
  preview <- InspectFile(fn_Book, preview_rows = 2, quiet = TRUE)
  expect_equal(preview$preview$Variable, names(iris)[1:2])
  expect_equal(preview$extension, "csv")
})

test_that("variable selection distinguishes ordered scales and preserves labels", {
  df_Test <- data.frame(group = factor(c("A","B","A")), severity = ordered(1:3),
    binary = ordered(c(1,2,1)), value = 1:3)
  attr(df_Test$group, "label") <- "Treatment group"
  expect_equal(GetCatVars(df_Test), c("group","severity","binary"))
  expect_equal(GetCatVars(df_Test, Ordinal = FALSE), "group")
  expect_equal(GetBinaryVars(df_Test), c("group", "binary"))
  expect_equal(GetBinaryVars(df_Test, Ordinal = FALSE), "group")
  expect_equal(RemoveString(names(df_Test), GetCatVars(df_Test)), "value")
  df_Changed <- ReverseFactorLevels(df_Test, "group")
  expect_identical(levels(df_Changed$group), c("B","A"))
  expect_identical(as.character(df_Changed$group), as.character(df_Test$group))
  expect_equal(attr(df_Changed$group, "label"), "Treatment group")
})

test_that("KeepEnv changes only the nominated environment", {
  scope <- list2env(list(a = 3, b = 5), parent = emptyenv())
  preview <- KeepEnv("a", Env = scope, DryRun = TRUE, quiet = TRUE)
  expect_equal(preview$removed, "b")
  expect_equal(ls(scope), c("a","b"))
  KeepEnv("a", Env = scope, quiet = TRUE)
  expect_equal(ls(scope), "a")
  expect_equal(scope$a, 3)
})

test_that("sample schedule and transition plots keep visits and use the codebook", {
  df_Test <- data.frame(id = rep(1:4, each = 3), visit = rep(1:3, 4),
    status = rep(c(0,1,0), 4))
  df_Book <- data.frame(Variable = "visit", Label = "Visit number")
  schedule <- PlotSamplingSchedule(df_Test, "id", "visit", codebook = df_Book)
  expect_equal(schedule$sampling$labels$x, "Visit number")
  expect_equal(nrow(schedule$sampling$data), nrow(df_Test))
  transitions <- PlotSwimmerTransitions(df_Test, id, visit, status, return_data = TRUE)
  expect_equal(nrow(transitions$participant_summary), 4)
  expect_equal(nrow(transitions$plot_data), nrow(df_Test))
})

test_that("dates on the time distribution axis are decimal years", {
  skip_if_not_installed("ggdist")
  skip_if_not_installed("lubridate")
  df_Dates <- data.frame(draw = as.Date(c("2020-01-01", "2020-07-02", "2021-01-01")))
  plot <- PlotTimeDistribution(df_Dates, "draw")
  expect_equal(plot$data$Year, c(2020,2020.5,2021))
})

test_that("annotation helpers keep the correlation and difference heatmaps distinct", {
  df_Test <- droplevels(iris[1:100, ])
  r <- PlotCorrelationsHeatmap(df_Test, predictor_vars = names(iris)[1:2])
  plot <- add_r_and_stars(r, star_from = "raw")
  expect_s3_class(plot, "ggplot")
  expect_true(any(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomText"), logical(1))))
  difference <- PlotCorrelationComparisons(df_Test, "Sepal.Length", "Sepal.Width", "Species",
    comparison_group = "versicolor", reference_group = "setosa")
  annotated <- add_delta_r_and_stars(difference, star_from = "fdr")
  expect_equal(annotated$data$DeltaR, difference$FDRCorrected$plot$data$DeltaR)
  with_caption <- annotated + geom_starcaption(IncludeTrendSymbol = TRUE)
  expect_match(with_caption$labels$caption, "+", fixed = TRUE)
})

test_that("WGCNA plots preserve module order and signed fit", {
  skip_if_not_installed("WGCNA")
  df_Fit <- data.frame(Power = 1:3, slope = c(1,-1,-2),
    SFT.R.sq = c(.2,.6,.8), mean.k. = c(8,6,3))
  tree <- stats::hclust(stats::dist(iris[1:10, 1:4]))
  network <- structure(list(gene_tree = tree, module_colors = rep(c("blue","brown"), 5),
    soft_threshold = list(fit_indices = df_Fit)), class = "feature_wgcna_obj")
  plot <- WGCNA_PlotSoftThreshold(network)
  expect_equal(plot$data$Value, c(-.2,.6,.8,8,6,3))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(WGCNA_PlotDendrogram(network), network)
})

test_that("saving an anomaly explorer protects an existing review", {
  skip_if_not_installed("DT")
  folder <- withr::local_tempdir()
  fn_Page <- file.path(folder, "review.html")
  df_Visits <- data.frame(ID = 1:60, Visit = as.Date("2024-01-01") + c(0:58, 900))
  result <- Anomaly_Detect(df_Visits, "Visit", id_var = "ID", methods = "dates")
  Anomaly_SaveExplorer(result, fn_Page, self_contained = FALSE)
  expect_true(file.size(fn_Page) > 0)
  expect_error(Anomaly_SaveExplorer(result, fn_Page), "overwrite")
})
