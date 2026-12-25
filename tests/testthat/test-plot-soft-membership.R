TinyMembershipModel <- function(k, hard = FALSE) {
  probability <- matrix(seq_len(4L * k), 4L, k)
  probability <- probability / rowSums(probability)
  if (hard) {
    probability[] <- 0
    probability[cbind(1:4, rep(seq_len(k), length.out = 4))] <- 1
  }
  colnames(probability) <- paste0("SoftProb_", seq_len(k))
  ordered <- t(apply(probability, 1, sort, decreasing = TRUE))
  df_People <- dplyr::bind_cols(tibble::tibble(.row_id = 1:4, SOM_Node = 1:4,
    Cluster = max.col(probability, ties.method = "first")), tibble::as_tibble(probability))
  df_People$SoftEntropy <- -rowSums(probability * log(pmax(probability, .Machine$double.eps))) / log(k)
  df_People$SoftMargin <- ordered[, 1] - ordered[, 2]
  df_People$Flag_BoundaryParticipant <- df_People$SoftMargin < .2 | df_People$SoftEntropy > .6
  df_People$BoundaryReason <- ifelse(df_People$Flag_BoundaryParticipant, "both", NA_character_)
  df_People$FitClass <- SciDataReportR:::.SOMFitClass(rep(TRUE, 4), rep(FALSE, 4), boundary = df_People$Flag_BoundaryParticipant)
  df_People$SOM_Distance <- c(.1, .2, .3, .4)
  tables <- SciDataReportR:::.SOMBoundaryTables(df_People, .2, .6)
  structure(list(ModelFit = c(list(individual = df_People), tables), DataWithClusters = df_People,
    Specification = list(projection = list(boundary_margin_threshold = .2, boundary_entropy_threshold = .6))),
    class = c("Pipeline_SOM_MClust", "list"))
}

test_that("membership plots work for two, three, four, five and six clusters and hard probabilities", {
  for (k in c(2L, 3L, 4L, 5L, 6L)) for (hard in c(FALSE, TRUE)) {
    model <- TinyMembershipModel(k, hard)
    before <- model$ModelFit$boundary_threshold_grid
    set.seed(56)
    rng <- .Random.seed
    result <- SOM_PlotSoftMembership(model)
    expect_identical(.Random.seed, rng)
    expect_named(result$plots, c("Polygon", "MarginEntropy", "ThresholdCurves", "ThresholdGrid"))
    for (plot in result$plots) expect_warning(ggplot2::ggplotGrob(plot), NA)
    expect_identical(result$plots$Polygon$scales$get_scales("colour")$name, "Cluster")
    point_layer <- which(vapply(result$plots$Polygon$layers,
      function(layer) inherits(layer$geom, "GeomPoint"), logical(1)))[3]
    point_data <- ggplot2::ggplot_build(result$plots$Polygon)$data[[point_layer]]
    expect_equal(point_data$shape, ifelse(result$data$polygon$Flag_BoundaryParticipant, 17, 16))
    if (k >= 3L) {
      expect_s3_class(result$plots$Polygon$layers[[1]]$geom, "GeomTile")
      expect_identical(result$plots$Polygon$scales$get_scales("fill")$name, "Boundary rule here")
    }
    expect_false(any(c("subtitle", "caption") %in% names(result$plots$Polygon$labels)))
    expect_s3_class(result$plots$Polygon$coordinates, "CoordCartesian")
    expect_equal(result$plots$Polygon$coordinates$ratio, 1)
    expect_s3_class(result$plots$Polygon$theme$axis.text, "element_blank")
    expect_s3_class(result$plots$Polygon$theme$axis.ticks, "element_blank")
    expect_s3_class(result$plots$Polygon$theme$panel.grid, "element_blank")
    expect_identical(result$plots$Polygon$theme$legend.position, "right")
    expect_identical(result$plots$MarginEntropy$theme$legend.position, "right")
    expect_identical(result$plots$ThresholdGrid$theme$legend.position, "bottom")
    expect_identical(result$plots$ThresholdGrid$labels$x, "Boundary if margin below …")
    expect_identical(result$plots$ThresholdGrid$labels$y, "Boundary if entropy above …")
    expect_identical(result$plots$MarginEntropy$labels$x, "Soft margin")
    expect_identical(result$plots$MarginEntropy$labels$y, "Normalized soft entropy")
    expect_null(result$plots$Polygon$labels$caption)
    df_GridPlot <- ggplot2::ggplot_build(result$plots$ThresholdGrid)$data
    expect_identical(df_GridPlot[[2]]$colour, SciDataReportR:::.SciDataContrastText(df_GridPlot[[1]]$fill))
    border <- result$plots$ThresholdGrid$layers[[3]]
    expect_s3_class(border$geom, "GeomTile")
    expect_true(is.na(border$aes_params$fill))
    expect_equal(border$data$Margin, .2)
    expect_equal(border$data$Entropy, .6)
    expect_false(any(vapply(result$plots$ThresholdGrid$layers,
      function(layer) inherits(layer$geom, "GeomPoint"), logical(1))))
    labels <- ggplot2::ggplot_build(result$plots$MarginEntropy)$data
    expect_equal(labels[[4]]$label, "margin = 0.20")
    expect_equal(labels[[5]]$label, "entropy = 0.60")
    expect_equal(nrow(result$data$vertices), k)
    expect_true(all(result$data$polygon$RemainingProbability >= 0))
    expect_identical(result$data$threshold_grid[names(before)], before)
    preview <- SOM_PlotSoftMembership(model, color_by = "SOM_Distance",
      margin_thresholds = c(.1, .3), entropy_thresholds = c(.4, .8))
    expect_identical(model$ModelFit$boundary_threshold_grid, before)
    current <- preview$data$threshold_grid$Margin == .2 & preview$data$threshold_grid$Entropy == .6
    expect_equal(preview$data$threshold_grid$BoundaryPct[current], mean(model$DataWithClusters$Flag_BoundaryParticipant))
    for (plot in preview$plots) expect_warning(ggplot2::ggplotGrob(plot), NA)
  }
})

test_that("person color scales agree even when polygon omits a cluster's people", {
  model <- TinyMembershipModel(5L, hard = TRUE)
  for (color_by in c("FitClass", "Cluster", "SOM_Distance")) {
    result <- SOM_PlotSoftMembership(model, clusters = 1:3, color_by = color_by, shading = "none")
    polygon <- ggplot2::ggplot_build(result$plots$Polygon)$plot$scales$get_scales("colour")
    scatter <- ggplot2::ggplot_build(result$plots$MarginEntropy)$plot$scales$get_scales("colour")
    expect_identical(polygon$name, scatter$name)
    expect_identical(polygon$get_limits(), scatter$get_limits())
    values <- result$data$people[[color_by]]
    expect_identical(polygon$map(values), scatter$map(values))
  }
  model$ModelFit$boundary_threshold_grid$BoundaryPct <- rep(c(0, .5, 1), length.out =
    nrow(model$ModelFit$boundary_threshold_grid))
  result <- SOM_PlotSoftMembership(model)
  text <- ggplot2::ggplot_build(result$plots$ThresholdGrid)$data[[2]]$colour
  expect_setequal(text, c("black", "white"))
})

test_that("membership plots support projected singletons and exclude unmapped people", {
  model <- TinyMembershipModel(5L)
  model$DataWithClusters$Marker <- structure(1:4, label = "Marker label")
  labelled <- SOM_PlotSoftMembership(model, color_by = "Marker")
  expect_identical(labelled$plots$Polygon$scales$get_scales("colour")$name, "Marker label")
  df_People <- model$DataWithClusters[1:2, ]
  df_People$SOM_Node[2] <- NA_integer_
  df_People$FitClass[2] <- "Not mapped (incomplete data)"
  projected <- structure(list(ProjectionFit = c(list(individual = df_People,
    policy = list(boundary_margin_threshold = .2, boundary_entropy_threshold = .6)),
    SciDataReportR:::.SOMBoundaryTables(df_People[1, ], .2, .6)), DataWithClusters = df_People), class = c("Project_SOMClust", "list"))
  expect_message(result <- SOM_PlotSoftMembership(projected, clusters = c(1, 3, 5), shading = "none"), "1 unmapped")
  expect_equal(result$excluded_n, 1L)
  expect_equal(nrow(result$data$people), 1L)
  for (plot in result$plots) expect_warning(ggplot2::ggplotGrob(plot), NA)
  projected$DataWithClusters$SOM_Node[] <- NA_integer_
  expect_message(empty <- SOM_PlotSoftMembership(projected), "2 unmapped")
  expect_equal(nrow(empty$data$people), 0L)
  for (plot in empty$plots) expect_warning(ggplot2::ggplotGrob(plot), NA)
  expect_error(SOM_PlotSoftMembership(model, clusters = c(1, 1, 2)), "distinct")
  expect_error(SOM_PlotSoftMembership(model, color_by = "absent"), "color_by")
  expect_error(SOM_PlotSoftMembership(model, margin_thresholds = Inf), "finite")
})

test_that("membership plots accept embedded fitted and projected objects", {
  model <- ProjectionTestModel("hard")
  result <- suppressMessages(suppressWarnings(Cluster_Project(model, EmbeddedTestData("Projection")[1, , drop = FALSE], benchmark_resamples = 5L)))
  for (object in list(model, result)) {
    plots <- SOM_PlotSoftMembership(object)
    for (plot in plots$plots) expect_warning(ggplot2::ggplotGrob(plot), NA)
  }
})


test_that("polygon guides, outlines and outside corner labels remain readable", {
  model <- TinyMembershipModel(3L)
  model$DataWithClusters$NoveltyP <- c(.001, 1, .05, .01)
  result <- SOM_PlotSoftMembership(model, color_by = "NoveltyP")
  polygon <- result$plots$Polygon
  expect_s3_class(ggplot2::ggplotGrob(polygon), "gtable")
  expect_identical(polygon$scales$get_scales("colour")$breaks, c(1, .1, .05, .01, .001))
  expect_identical(polygon$data$NoveltyP, sort(model$DataWithClusters$NoveltyP, decreasing = TRUE))
  expect_identical(result$data$polygon$NoveltyP, model$DataWithClusters$NoveltyP)
  expect_identical(result$data$people$NoveltyP, model$DataWithClusters$NoveltyP)
  points <- Filter(function(layer) inherits(layer$geom, "GeomPoint"), polygon$layers)
  expect_identical(points[[1]]$aes_params$colour, "grey20")
  expect_identical(points[[1]]$aes_params$shape, 1)
  text <- Filter(function(layer) inherits(layer$geom, "GeomText"), polygon$layers)[[1]]$data
  expect_true(all(text$PolygonY[text$Cluster %in% result$data$vertices$Cluster[1:2]] < 0))
  expect_gt(text$PolygonY[3], sqrt(3) / 2)
  shading <- polygon$layers[[1]]$data
  expect_gt(length(unique(shading$PolygonX)), 140L)
  expect_identical(polygon$scales$get_scales("fill")$name, "Boundary rule here")
  expect_true(all(!is.na(shading$Rule)))
  expect_identical(polygon$theme$legend.box, "vertical")
  for (value in c(.1, 0, 1, NA_real_)) {
    model$ModelFit$boundary_threshold_grid$BoundaryPct[] <- value
    plots <- SOM_PlotSoftMembership(model)
    expect_s3_class(ggplot2::ggplotGrob(plots$plots$ThresholdGrid), "gtable")
    expect_identical(plots$plots$ThresholdGrid$scales$get_scales("fill")$limits,
      if (is.na(value)) c(0, 1) else c(value, value))
  }
  model$ModelFit$boundary_threshold_grid$BoundaryPct <- seq(0, .08,
    length.out = nrow(model$ModelFit$boundary_threshold_grid))
  grid <- SOM_PlotSoftMembership(model)$plots$ThresholdGrid
  expect_equal(grid$scales$get_scales("fill")$limits, c(0, .08))
  expect_s3_class(ggplot2::ggplotGrob(grid), "gtable")
  for (cutoffs in list(c(0, 1), c(.2, 1), c(0, .6))) {
    model$Specification$projection$boundary_margin_threshold <- cutoffs[1]
    model$Specification$projection$boundary_entropy_threshold <- cutoffs[2]
    polygon <- SOM_PlotSoftMembership(model)$plots$Polygon
    expect_s3_class(ggplot2::ggplotGrob(polygon), "gtable")
    expect_identical(polygon$scales$get_scales("fill")$name, "Boundary rule here")
  }
})


test_that("rule shading legend uses certified categories without person glyphs", {
  result <- SOM_PlotSoftMembership(TinyMembershipModel(4L))
  polygon <- result$plots$Polygon
  expect_s3_class(ggplot2::ggplotGrob(polygon), "gtable")
  scale <- polygon$scales$get_scales("fill")
  expect_identical(scale$name, "Boundary rule here")
  expect_true(all(levels(result$data$shading$Rule) %in% names(scale$palette(3))))
  points <- Filter(function(layer) inherits(layer$geom, "GeomPoint"), polygon$layers)
  expect_false("fill" %in% names(points[[3]]$show.legend))
})

test_that("polygon vertices include every cluster and contain all probability averages", {
  for (k in c(2L, 3L, 4L, 6L)) {
    model <- TinyMembershipModel(k)
    result <- SOM_PlotSoftMembership(model)
    vertices <- result$data$vertices
    expect_identical(vertices$Cluster, seq_len(k))
    v <- as.matrix(vertices[c("PolygonX", "PolygonY")])
    probability <- as.matrix(model$DataWithClusters[paste0("SoftProb_", seq_len(k))])
    xy <- as.matrix(result$data$polygon[c("PolygonX", "PolygonY")])
    expect_equal(unname(xy), unname(probability %*% v))
    if (k == 2L) {
      expect_equal(xy[, 2], rep(0, nrow(xy)))
      expect_true(all(xy[, 1] >= 0 & xy[, 1] <= 1))
    } else {
      # The sign of each edge cross-product agrees for points inside a convex polygon.
      edges <- v[c(2:k, 1L), , drop = FALSE] - v
      cross <- vapply(seq_len(k), function(j)
        edges[j, 1] * (xy[, 2] - v[j, 2]) - edges[j, 2] * (xy[, 1] - v[j, 1]),
        numeric(nrow(xy)))
      expect_true(all(cross >= -1e-12) || all(cross <= 1e-12))
      lengths <- sqrt(rowSums(edges^2))
      expect_equal(lengths, rep(lengths[1], k))
    }
    raster <- vapply(result$plots$Polygon$layers,
      function(layer) inherits(layer$geom, "GeomTile"), logical(1))
    expect_identical(any(raster), k >= 3L)
    expect_s3_class(ggplot2::ggplotGrob(result$plots$Polygon), "gtable")
    labels <- Filter(function(layer) inherits(layer$geom, "GeomText"), result$plots$Polygon$layers)[[1]]
    expect_setequal(labels$data$Cluster, seq_len(k))
    expect_true(all(sqrt(rowSums(sweep(as.matrix(labels$data[c("PolygonX", "PolygonY")]),
      2, colMeans(v), "-")^2)) > sqrt(rowSums(sweep(v, 2, colMeans(v), "-")^2))))
  }
  subset <- SOM_PlotSoftMembership(TinyMembershipModel(6L), clusters = c(2, 4, 6), shading = "none")
  expect_equal(subset$data$vertices$Cluster, c(2, 4, 6))
  expect_null(subset$plots$Polygon$labels$caption)
  expect_true(all(subset$data$polygon$RemainingProbability >= 0))
  expect_false(any(vapply(subset$plots$Polygon$layers,
    function(layer) inherits(layer$geom, "GeomTile"), logical(1))))
  # The default rule shading falls back to none for a subset, with a note
  default_subset <- SOM_PlotSoftMembership(TinyMembershipModel(6L), clusters = c(2, 4, 6))
  expect_true(any(grepl("without shading", default_subset$notes)))
})


test_that("three-cluster rule shading matches exact point fibres and restores RNG", {
  model <- TinyMembershipModel(3L)
  set.seed(73)
  before <- .Random.seed
  result <- SOM_PlotSoftMembership(model)
  expect_identical(.Random.seed, before)
  df_Shading <- result$data$shading
  p3 <- 2 * df_Shading$PolygonY / sqrt(3)
  p2 <- df_Shading$PolygonX - p3 / 2
  p <- cbind(1 - p2 - p3, p2, p3)
  sorted <- t(apply(p, 1L, sort, decreasing = TRUE))
  flag <- sorted[, 1] - sorted[, 2] < .2 |
    -rowSums(p * log(pmax(p, .Machine$double.eps))) / log(3) > .6
  expect_gte(mean((df_Shading$Rule == "Always flagged") == flag), .99)
  expect_false(any(df_Shading$Rule == "Depends on hidden probabilities"))
  expect_true(all(df_Shading$Certified))
  expect_identical(SOM_PlotSoftMembership(model)$data$shading, df_Shading)
  expect_identical(.Random.seed, before)
  expect_true(is.integer(df_Shading$SampleN))
  expect_error(SOM_PlotSoftMembership(model, shading_n = 0), "positive integer")
  expect_error(SOM_PlotSoftMembership(model, shading_rule = "either"), "unused argument")
  expect_error(SOM_PlotSoftMembership(model, seed = NA), "seed")
})

test_that("shading leaves an absent random stream absent", {
  had_seed <- exists(".Random.seed", globalenv(), inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", globalenv())
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, globalenv()) else
      if (exists(".Random.seed", globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  })
  if (had_seed) rm(".Random.seed", envir = globalenv())
  SOM_PlotSoftMembership(TinyMembershipModel(4L), shading_n = 1000L)
  expect_false(exists(".Random.seed", globalenv(), inherits = FALSE))
})

test_that("threshold curves are monotone and include the exact saved setting", {
  for (hard in c(FALSE, TRUE)) {
    model <- TinyMembershipModel(5L, hard)
    before <- model
    result <- SOM_PlotSoftMembership(model, shading_n = 1000L)
    curves <- result$data$threshold_curves
    for (curve in split(curves, curves$EntropyRule)) expect_true(all(diff(curve$BoundaryPct) >= 0))
    current <- curves$Margin == .2 & !is.na(curves$Entropy) & abs(curves$Entropy - .6) < 1e-12
    expect_equal(curves$BoundaryPct[current], mean(model$DataWithClusters$Flag_BoundaryParticipant))
    expect_true("entropy rule off" %in% curves$EntropyRule)
    off <- is.na(curves$Entropy)
    expect_equal(curves$BoundaryPct[off], vapply(curves$Margin[off], function(cutoff)
      mean(model$DataWithClusters$SoftMargin < cutoff), numeric(1)))
    expect_identical(result$plots$ThresholdCurves$labels$title,
      "Boundary sensitivity to membership cut-offs")
    expect_s3_class(ggplot2::ggplotGrob(result$plots$ThresholdCurves), "gtable")
    expect_identical(model, before)
  }
  model <- TinyMembershipModel(3L)
  model$Specification$projection$boundary_margin_threshold <- .72
  model$Specification$projection$boundary_entropy_threshold <- .637
  result <- SOM_PlotSoftMembership(model, margin_thresholds = c(.12, .83), shading_n = 1000L)
  expect_true(all(c(.72, .83) %in% result$data$threshold_curves$Margin))
  expect_true(.637 %in% result$data$threshold_curves$Entropy)
})
