# A hand-built screen so the selection rule can be tested without fitting maps
FakeSOMGridScreen <- function(n, p, sides, qe = NULL, one_person = NULL, empty = NULL,
    te = NULL, trust = NULL, jitter_sd = 0.25) {
  k <- length(sides)
  x <- list(
    table = data.frame(Side = sides, Nodes = sides^2, PeoplePerNode = n / sides^2,
      KappaJitter = rep(1, k), QuantizationError = if (is.null(qe)) rep(5, k) else qe,
      SmoothedOnePersonNodeShare = if (is.null(one_person)) rep(0, k) else one_person,
      SmoothedEmptyNodeShare = if (is.null(empty)) rep(0, k) else empty,
      TopographicError = if (is.null(te)) rep(0.3, k) else te,
      Trustworthiness = if (is.null(trust)) rep(0.95, k) else trust),
    settings = list(n = n, p = p, jitter_sd = rep_len(jitter_sd, p), refits = 2L))
  class(x) <- "SOMGridScreen"
  x
}

test_that("the 5 * sqrt(n) target is chosen when it lies inside the allowed range", {
  # n = 405: target round(sqrt(5 * sqrt(405))) = 10; p = 5: floor 8, cap 12
  x <- SOM_SelectGrid(FakeSOMGridScreen(405, 5, 6:12))
  expect_identical(x$selection$target, 10L)
  expect_identical(x$selection$floor, 4L)
  expect_identical(x$selection$side, 10L)
  expect_identical(x$selection$ceiling_binding, "cap")
  expect_true(x$table$Chosen[x$table$Side == 10])
})

test_that("the sparsity ceiling moves the target down and is reported", {
  x <- SOM_SelectGrid(FakeSOMGridScreen(405, 5, 6:12,
    one_person = c(0, 0, 0, .02, .05, .08, .15)))
  expect_identical(x$selection$ceiling, 11L)
  expect_identical(x$selection$side, 10L)
  x <- SOM_SelectGrid(FakeSOMGridScreen(405, 5, 6:12,
    one_person = c(0, 0, 0, .02, .12, .2, .3)))
  expect_identical(x$selection$ceiling_binding, "sparsity")
  expect_identical(x$selection$side, 9L)
  expect_match(x$selection$reason, "moved down to the sparsity ceiling")
  # Empty nodes have their own cap
  x <- SOM_SelectGrid(FakeSOMGridScreen(405, 5, 6:12, empty = c(0, 0, 0, 0, .06, .1, .2)))
  expect_identical(x$selection$side, 9L)
})

test_that("noise comparisons do not affect grid selection", {
  screen <- FakeSOMGridScreen(405, 5, 6:12,
    qe = c(.83, .76, .69, .63, .58, .53, .49))
  x <- SOM_SelectGrid(screen)
  expect_equal(x$settings$noise_distance, 0.25 * sqrt(5))
  expect_identical(x$selection$side, 10L)
  expect_false(x$table$FinerThanNoise[x$table$Side == 10])
  explicit <- SOM_SelectGrid(x, noise_sd = 0.3)
  measured <- SOM_SelectGrid(screen, reliability = 0.91)
  expect_true(explicit$table$FinerThanNoise[explicit$table$Side == 10])
  expect_equal(explicit$selection, x$selection)
  expect_equal(measured$selection, x$selection)
  expect_equal(measured$table$FinerThanNoise, explicit$table$FinerThanNoise)
  expect_setequal(names(x$selection$ceilings), c("sparsity", "cap"))
  large <- SOM_SelectGrid(FakeSOMGridScreen(25000, 4, c(8, 10, 16, 28),
    qe = c(.54, .49, .39, .29)))
  expect_identical(large$selection$side, 28L)
  expect_true(large$table$FinerThanNoise[large$table$Side == 10])
})

test_that("large samples are capped at 30 nodes per variable, or max_nodes", {
  # Large made-up cohort counts exercise the absolute cap.
  expect_warning(x <- SOM_SelectGrid(FakeSOMGridScreen(20000, 15, 11:22)), "was not screened")
  expect_identical(x$selection$target, 27L)
  expect_identical(x$selection$side, 27L)
  expect_identical(x$selection$ceiling_binding, "cap")
  expect_match(x$selection$ceiling_label, "30-nodes-per-variable")
  x <- SOM_SelectGrid(x, max_nodes = 300)
  expect_identical(x$selection$side, 17L)
  expect_match(x$selection$ceiling_label, "300-node cap")
})

test_that("floor conflicts error and the target is the sole selection rule", {
  x <- SOM_SelectGrid(FakeSOMGridScreen(120, 20, 5:12))
  expect_identical(x$selection$side, 8L)
  expect_error(SOM_SelectGrid(FakeSOMGridScreen(120, 20, 5:12,
    one_person = c(0, 0, 0, .2, .3, .4, .5, .6))), "No feasible grid")
  expect_error(SOM_SelectGrid(x, select = "largest_feasible"), "arg")
})

test_that("seed-plus-jitter kappa is descriptive", {
  x <- FakeSOMGridScreen(405, 5, 6:12)
  x$table$KappaJitter <- c(.9, .9, .8, .7, .5, .2, .1)
  selected <- SOM_SelectGrid(x)
  expect_equal(selected$selection$side, 10L)
  expect_equal(selected$table$KappaJitter, x$table$KappaJitter)
  expect_setequal(names(selected$selection$ceilings), c("sparsity", "cap"))
})

test_that("map checks warn for a folded map, low trustworthiness, or a too-small screen", {
  expect_warning(SOM_SelectGrid(FakeSOMGridScreen(405, 5, 6:12, te = c(.3, .3, .3, .3, .6, .3, .3))),
    "folded")
  expect_warning(SOM_SelectGrid(FakeSOMGridScreen(405, 5, 6:12, trust = rep(.7, 7))),
    "Trustworthiness")
  expect_warning(SOM_SelectGrid(FakeSOMGridScreen(20000, 15, 11:15)), "was not screened")
})

test_that("selection settings are validated", {
  x <- FakeSOMGridScreen(405, 5, 6:12)
  expect_error(SOM_SelectGrid(list()), "SOMGridScreen")
  expect_error(SOM_SelectGrid(x, min_nodes_per_variable = 0), "min_nodes_per_variable")
  expect_error(SOM_SelectGrid(x, max_nodes_per_variable = 2), "at least min_nodes_per_variable")
  expect_error(SOM_SelectGrid(x, max_nodes = 2), "max_nodes")
})

test_that("candidate k with too few nodes per cluster give one warning", {
  expect_warning(low <- SciDataReportR:::.WarnSOMNodesPerCluster(100, c(2, 5, 11, 12), 10),
    "k = 11, 12")
  expect_identical(low, c(11, 12))
  expect_silent(SciDataReportR:::.WarnSOMNodesPerCluster(100, 2:10, 10))
  expect_silent(SciDataReportR:::.WarnSOMNodesPerCluster(100, 2:20, NULL))
})

test_that("SOM_ScreenGrid measures real maps and trains the pipeline's map", {
  skip_if_not_installed("kohonen")
  set.seed(4411)
  df <- EmbeddedTestData()
  names(df) <- c("A", "B", "C")
  screen <- suppressWarnings(SOM_ScreenGrid(df, c("A", "B", "C"), sides = 4:7, refits = 2, max_empty_prop = 1, max_one_person_prop = 1))
  expect_s3_class(screen, "SOMGridScreen")
  expect_identical(screen$table$Side, 4:7)
  expect_true(all(c("QuantizationError", "VarianceCaptured", "TopographicError", "Trustworthiness",
    "Continuity", "EmptyNodeShare", "OnePersonNodeShare", "LowDensityNodeShare", "KappaSeed", "KappaJitter",
    "SmoothedOnePersonNodeShare", "SmoothedEmptyNodeShare", "PassFloor", "PassSparsity", "FinerThanNoise", "PassCap",
    "Chosen") %in% names(screen$table)))
  expect_true(all(diff(screen$table$QuantizationError) < 0))
  expect_equal(nrow(screen$refits), 4L * 2L)
  expect_equal(nrow(screen$pairs), 4L * 1L)
  expect_equal(sum(screen$table$Chosen), as.integer(screen$selection$side %in% screen$table$Side))
  expect_s3_class(plot(screen), "ggplot")
  expect_identical(plot(screen), screen$plots$screen)
  legacy <- screen; legacy$plots <- NULL
  expect_s3_class(plot(legacy), "ggplot")
  expect_identical(screen$plots$screen$facet$params$ncol, 1)
  expect_false(screen$plots$screen$facet$params$free$x)
  expect_equal(attr(screen$plots$screen, "recommended_height"), 9)
  expect_s3_class(ggplot2::ggplotGrob(screen$plots$screen), "gtable")
  expect_s3_class(ggplot2::ggplotGrob(plot(screen)), "gtable")
  expect_true(any(vapply(screen$plots$screen$layers, function(layer)
    inherits(layer$geom, "GeomText") || inherits(layer$geom, "GeomTextRepel"), logical(1))))
  expect_equal(nrow(SOM_GridDecisionTable(screen)), 4L)
  expect_true("QE below noise level" %in% names(SOM_GridDecisionTable(screen)))
  expect_output(print(screen), "Chosen")

  # Deterministic for a given seed
  again <- suppressWarnings(SOM_ScreenGrid(df, c("A", "B", "C"), sides = 4:7, refits = 2, max_empty_prop = 1, max_one_person_prop = 1))
  expect_equal(again$table, screen$table)

  # The first seed refit is exactly the map the pipeline trains with the same seed
  zmat <- as.matrix(ZScore_CreateObject(df, c("A", "B", "C"), names_prefix = "Z_")$ZScores)
  m1 <- SciDataReportR:::.FitSOMGridScreen(zmat, 5L, SciDataReportR:::.ClusterSeeds(23492L, TRUE)$seed_som, "hexagonal", "gaussian", 100L)
  q1 <- SciDataReportR:::.SOMGridMapQuality(m1, zmat, 3L)
  expect_equal(unname(q1$metrics[["QuantizationError"]]),
    screen$refits$QuantizationError[screen$refits$Side == 5 & screen$refits$Refit == 1])
  model <- suppressWarnings(suppressMessages(CreateClusterModel_SOM_MClust(df,
    c("A", "B", "C"), method = "finalize", final_k = 2L, final_model = 1L,
    som_xdim = 5L, som_ydim = 5L, seed = 23492L, Relabel = FALSE)))
  expect_identical(model$Specification$seeds$seed_som, 23492L)
  expect_equal(model$ModelInfo_SOM$som_codes, m1$codes[[1]], ignore_attr = TRUE)


  expect_error(SOM_ScreenGrid(df, c("A", "B", "C"), jitter_sd = c(.1, .2)), "jitter_sd")
  expect_error(SOM_ScreenGrid(df, "Z"), "variables")
})

test_that("the pipeline validates grid_screen_args", {
  df <- EmbeddedAB()
  expect_error(CreateClusterModel_SOM_MClust(df, c("A", "B"), k_range = 2, models = 1,
    grid_screen_args = list(seed_som = 1)), "grid_screen_args")
  expect_error(CreateClusterModel_SOM_MClust(df, c("A", "B"), k_range = 2, models = 1,
    grid_screen_args = list(1)), "grid_screen_args")
})

test_that("measurement reliability resolves noise without changing stability jitter", {
  df_Input <- EmbeddedTestData()[1:100, ]
  args <- list(data = df_Input, variables = names(df_Input), sides = 3:4, refits = 2L,
    som_epochs = 5L, max_empty_prop = 1, max_one_person_prop = 1,
    pair_sample = 100L, trust_sample = 50L)
  assumed <- suppressWarnings(do.call(SOM_ScreenGrid, args))
  measured <- suppressWarnings(do.call(SOM_ScreenGrid, c(args, list(reliability = c(.84, .91, .96)))))
  explicit <- suppressWarnings(do.call(SOM_ScreenGrid, c(args, list(noise_sd = c(.4, .3, .2)))))
  expect_identical(assumed$settings$noise_sd, rep(.25, 3L))
  expect_identical(assumed$settings$noise_source, "assumed")
  expect_null(assumed$plots$screen$labels$caption)
  expect_match(assumed$settings$noise_description, "assumed noise SD 0.25 per variable", fixed = TRUE)
  expect_equal(measured$settings$noise_sd, c(.4, .3, .2))
  expect_equal(measured$settings$noise_distance, sqrt(.4^2 + .3^2 + .2^2))
  expect_identical(measured$settings$jitter_sd, assumed$settings$jitter_sd)
  expect_identical(measured$refits, assumed$refits)
  expect_identical(measured$pairs, assumed$pairs)
  expect_identical(explicit$refits, assumed$refits)
  expect_equal(measured$selection, assumed$selection)
  expect_equal(explicit$selection, measured$selection)
  expect_identical(explicit$settings$noise_source, "explicit")
  expect_null(measured$plots$screen$labels$caption)
  expect_match(measured$settings$noise_description, "noise level from reliability")
  expect_s3_class(ggplot2::ggplotGrob(measured$plots$screen), "gtable")
  again <- suppressWarnings(SOM_SelectGrid(measured, max_empty_prop = 1, max_one_person_prop = 1))
  expect_identical(again$settings$noise_source, "reliability")
  expect_identical(again$settings$noise_sd, measured$settings$noise_sd)
  zero <- suppressWarnings(SOM_SelectGrid(assumed, reliability = 1, max_empty_prop = 1, max_one_person_prop = 1))
  expect_identical(zero$settings$noise_sd, rep(0, 3L))
  expect_error(do.call(SOM_ScreenGrid, c(args, list(reliability = 1.1))), "reliability")
  expect_error(do.call(SOM_ScreenGrid, c(args, list(reliability = c(.8, .9)))), "reliability")
  expect_error(SOM_SelectGrid(assumed, noise_sd = -1), "noise_sd")
  expect_error(SOM_SelectGrid(assumed, reliability = .9, noise_sd = .1), "not both")
  jitter <- suppressWarnings(do.call(SOM_ScreenGrid, c(args, list(jitter_sd = .4))))
  expect_identical(jitter$settings$noise_sd, assumed$settings$noise_sd)
  expect_identical(jitter$settings$jitter_sd, rep(.4, 3L))
  model <- suppressMessages(suppressWarnings(CreateClusterModel_SOM_MClust(df_Input, names(df_Input),
    method = "finalize", final_k = 2L, final_model = 1L, som_epochs = 5L,
    grid_screen_args = list(sides = 3:4, refits = 2L, max_empty_prop = 1,
      max_one_person_prop = 1, reliability = .9, pair_sample = 100L, trust_sample = 50L),
    mixture_control = list(mixture_bootstrap_n = 0L), Relabel = FALSE)))
  expect_identical(model$ModelInfo_SOM$grid_screen$settings$noise_source, "reliability")
  expect_equal(model$ModelInfo_SOM$grid_screen$settings$noise_sd, rep(sqrt(.1), 3L))
})
