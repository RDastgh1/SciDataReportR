# Made-up data only
test_that("CheckVariableDirection flags a reversed variable and the pipeline warns", {
  set.seed(1)
  base <- rnorm(150)
  df_Dir <- data.frame(a = base + rnorm(150, sd = .6), b = base + rnorm(150, sd = .6),
    c = base + rnorm(150, sd = .6), d = -base + rnorm(150, sd = .6))
  check <- CheckVariableDirection(df_Dir)
  expect_equal(check$Variable[check$Flag_Reversed], "d")
  expect_false(any(CheckVariableDirection(df_Dir[1:3])$Flag_Reversed))
  expect_warning(
    suppressMessages(CreateClusterModel_SOM_MClust(df_Dir, c("a", "b", "c", "d"), method = "finalize",
      final_k = 2L, final_model = 1L, som_xdim = 4L, som_ydim = 4L, som_epochs = 5L, Relabel = FALSE)),
    "correlate negatively.*: d\\.")
})

test_that("cluster_order = 'size' renumbers clusters largest first without changing the partition", {
  df_Input <- EmbeddedTestData()[1:160, ]
  args <- list(data = df_Input, variables = paste0("Var", 1:3), method = "finalize",
    final_k = 3L, final_model = 1L, som_xdim = 5L, som_ydim = 5L, som_epochs = 5L, Relabel = FALSE)
  fit_model <- suppressWarnings(suppressMessages(do.call(CreateClusterModel_SOM_MClust, args)))
  fit_size <- suppressWarnings(suppressMessages(do.call(CreateClusterModel_SOM_MClust, c(args, cluster_order = "size"))))
  map <- fit_size$ModelInfo_MClust$cluster_order
  expect_equal(map$Cluster, 1:3)
  expect_true(all(diff(map$Nodes) <= 0))
  expect_equal(fit_size$DataWithClusters$Cluster,
    match(fit_model$DataWithClusters$Cluster, map$MixtureComponent))
  expect_equal(fit_model$ModelInfo_MClust$cluster_order$MixtureComponent, 1:3)
  expect_match(fit_model$ModelInfo_MClust$criterion_basis, "SOM node prototypes")
  expect_true(is.data.frame(fit_model$DirectionCheck))
})

test_that("CheckSOMResiduals scales misfit by cross-fitted training residuals", {
  df_Input <- EmbeddedTestData()[1:160, ]
  fit <- suppressWarnings(suppressMessages(CreateClusterModel_SOM_MClust(df_Input, paste0("Var", 1:3),
    method = "finalize", final_k = 2L, final_model = 1L, som_xdim = 4L, som_ydim = 4L,
    som_epochs = 5L, Relabel = FALSE)))
  train <- CheckSOMResiduals(fit)
  expect_equal(nrow(train), 160L)
  expect_true(all(c("MaxResidual", "WorstVariable", "Flag_VariableMisfit") %in% names(train)))
  # scaled so the root-mean-square training residual is 1 on every variable
  resid <- as.matrix(train[paste0("Resid_Var", 1:3)])
  expect_equal(unname(sqrt(colMeans(resid^2))), rep(1, 3), tolerance = 1e-8)
  df_New <- df_Input[1:10, ]
  df_New$Var2 <- df_New$Var2 + 8 * stats::sd(df_Input$Var2)
  projected <- suppressWarnings(suppressMessages(ProjectCluster(fit, df_New)))
  new <- CheckSOMResiduals(projected)
  expect_equal(nrow(new), 10L)
  expect_true(mean(new$WorstVariable == "Var2") >= .8)
  expect_true(all(new$Flag_VariableMisfit))
  expect_error(CheckSOMResiduals(list()), "cross-fitted")
})

test_that("PlotMembershipNovelty draws the cut-off DistanceFit actually uses", {
  df_Input <- EmbeddedTestData()[1:160, ]
  fit <- suppressWarnings(suppressMessages(CreateClusterModel_SOM_MClust(df_Input, paste0("Var", 1:3),
    method = "finalize", final_k = 2L, final_model = 1L, som_xdim = 4L, som_ydim = 4L,
    som_epochs = 5L, Relabel = FALSE)))
  projected <- suppressWarnings(suppressMessages(ProjectCluster(fit, df_Input[1:10, ])))
  lines <- ggplot2::layer_data(PlotMembershipNovelty(projected), 1)$yintercept
  # n = 160 reference people: 0.001 is unreachable, so Outlier = 1 / 161
  expect_equal(sort(lines), sort(-log10(c(.01, 1 / 161))))
  expect_equal(sort(ggplot2::layer_data(PlotMembershipNovelty(fit), 1)$yintercept),
    sort(-log10(c(.01, 1 / 160))))
})

test_that("review plots take ncol and base_size", {
  df_Fit <- data.frame(Classes = rep(2:4, 2), Model = rep(c("A", "B"), each = 3),
    BIC = c(10, 9, 8, 11, 10, 9), Entropy = c(.8, .85, .9, .7, .75, .8), Silhouette = c(.2, .3, .25, .1, .2, .3))
  p <- PlotClusterFitReview(df_Fit, metrics = c("BIC", "Entropy", "Silhouette"), ncol = 2, base_size = 16)
  expect_equal(p$facet$params$ncol, 2L)
  expect_equal(p$theme$text$size, 16)
  expect_lt(attr(p, "recommended_height"), attr(PlotClusterFitReview(df_Fit,
    metrics = c("BIC", "Entropy", "Silhouette")), "recommended_height"))
  expect_error(PlotClusterFitReview(df_Fit, ncol = 0), "ncol")
})

test_that("identical HDBSCAN epsilon curves are nudged apart", {
  df_Fit <- data.frame(MinPts = rep(2:4, 3), Epsilon = rep(c(0, .05, .1), each = 3),
    Persistence = rep(c(1, 3, 2), 3))
  p <- PlotClusterFitReview(df_Fit, x = "MinPts", metrics = "Persistence")
  x_at_2 <- unique(ggplot2::layer_data(p, 1)$x[round(ggplot2::layer_data(p, 1)$x) == 2])
  expect_equal(length(x_at_2), 3L)
  expect_match(p$labels$caption, "nudged")
})

test_that("polygon corner labels are not clipped", {
  df_Input <- EmbeddedTestData()[1:160, ]
  fit <- suppressWarnings(suppressMessages(CreateClusterModel_SOM_MClust(df_Input, paste0("Var", 1:3),
    method = "finalize", final_k = 3L, final_model = 1L, som_xdim = 4L, som_ydim = 4L,
    som_epochs = 5L, Relabel = FALSE)))
  polygon <- suppressMessages(PlotSoftMembership(fit))$plots$Polygon
  expect_equal(polygon$coordinates$clip, "off")
  expect_equal(polygon$coordinates$limits$x, c(-.55, 1.55))
  # no boundary people projected -> no empty Boundary legend key
  projected <- suppressWarnings(suppressMessages(ProjectCluster(fit, df_Input[1:10, ])))
  projected$DataWithClusters$Flag_BoundaryParticipant <- FALSE
  shape <- ggplot2::ggplot_build(PlotMembershipNovelty(projected))$plot$scales$get_scales("shape")
  expect_equal(shape$get_limits(), "Not boundary")
  density <- projected$ProjectionFit$plots$training_vs_projected_distance_density
  expect_match(density$labels$title, "training \\(n=[0-9]+\\) vs projected \\(n=[0-9]+\\)")
})

test_that("PlotContinuousDistributions shows only the label by default", {
  df_Lab <- data.frame(a = rnorm(30), b = rnorm(30))
  attr(df_Lab$a, "label") <- "Alpha score"
  expect_equal(formals(PlotContinuousDistributions)$FacetLabelStyle[[2]], "auto")
})

test_that("HDBSCAN fit tables default to MinPts on the x axis", {
  df_Fit <- data.frame(MinPts = 2:4, Classes = c(5L, 3L, 2L), Persistence = c(1, 3, 2))
  p <- PlotClusterFitReview(df_Fit, metrics = "Persistence")
  expect_equal(rlang::as_label(p$mapping$x), "MinPts")
})

ChecksModel3 <- function() {
  df_Input <- EmbeddedTestData()[1:160, ]
  suppressWarnings(suppressMessages(CreateClusterModel_SOM_MClust(df_Input,
    paste0("Var", 1:3), method = "finalize", final_k = 3L, final_model = 1L,
    som_xdim = 5L, som_ydim = 5L, som_epochs = 5L, Relabel = FALSE)))
}

test_that("3D map thins people with max_people but keeps full node sizes", {
  skip_if_not_installed("plotly")
  model <- ChecksModel3()
  projected <- suppressWarnings(suppressMessages(ProjectCluster(model, EmbeddedTestData()[161:200, ])))
  full <- plotly::plotly_build(suppressMessages(PlotSOMMap3D(projected)))
  expect_message(thin <- PlotSOMMap3D(projected, max_people = 10), "random 10 of")
  thin <- plotly::plotly_build(thin)
  people <- function(w) sum(vapply(w$x$data, function(tr)
    if (identical(tr$legendgroup, "Projected people") || grepl("^Projected", tr$name %||% "")) sum(is.finite(as.numeric(tr$x))) else 0L, numeric(1)))
  nodes <- function(w) Filter(function(tr) identical(tr$name, "Nodes"), w$x$data)[[1]]$marker$size
  expect_lte(people(thin), 10)
  expect_equal(nodes(thin), nodes(full))
  seed_before <- .Random.seed
  suppressMessages(PlotSOMMap3D(projected, max_people = 10))
  expect_identical(.Random.seed, seed_before)
  expect_error(PlotSOMMap3D(projected, max_people = 0), "positive integer")
})

test_that("method comparison with zero resamples reports full-data fits only", {
  skip_if_not_installed("mclust")
  skip_if_not_installed("tidyLPA")
  data("SampleData", package = "SciDataReportR")
  candidates <- dplyr::tibble(CandidateID = c("mclust_2", "kmeans_2"),
    Method = c("mclust", "kmeans"), Classes = c(2L, 2L), Model = c(1L, NA_integer_))
  expect_message(benchmark <- suppressWarnings(CompareClusterMethodStability(SampleData,
    variables = c("age", "AXL", "Adiponectin"), candidates = candidates,
    stability_resamples = 0L, stability_cores = 1L)), "no refits")
  expect_equal(nrow(benchmark$decision_table), 2L)
  expect_true(all(is.na(benchmark$decision_table$StabilityARI_Mean)))
  expect_true(all(!is.na(benchmark$decision_table$SmallestClusterProportion)))
  expect_equal(nrow(benchmark$replicates), 0L)
  expect_error(CompareClusterMethodStability(SampleData, variables = "age",
    candidates = candidates, stability_resamples = -1L), "zero or a positive integer")
})

test_that("long plot titles are kept in full", {
  p <- ggplot2::ggplot() + ggplot2::labs(title = "one two three four five six seven eight nine ten")
  expect_identical(SciDataReportR:::.ClusterCleanPlotLabels(p)$labels$title,
    "one two three four five six seven eight nine ten")
})

test_that("membership polygon masks stay inside the plot limits", {
  polygon <- suppressMessages(PlotSoftMembership(ChecksModel3()))$plots$Polygon
  masks <- Filter(function(layer) inherits(layer$geom, "GeomPolygon"), polygon$layers)
  expect_length(masks, 1L)
  limits <- polygon$coordinates$limits
  expect_true(all(masks[[1]]$data$X >= limits$x[1] & masks[[1]]$data$X <= limits$x[2]))
  expect_true(all(masks[[1]]$data$Y >= limits$y[1] & masks[[1]]$data$Y <= limits$y[2]))
})
