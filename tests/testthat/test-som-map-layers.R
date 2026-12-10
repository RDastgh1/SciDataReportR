.SOMLayerModels <- new.env(parent = emptyenv())

SOMLayerModel <- function() {
  skip_if_not_installed("kohonen")
  skip_if_not_installed("aweSOM")
  skip_if_not_installed("tidyLPA")
  if (is.null(.SOMLayerModels$model)) {
    data("SimulatedPhenotypeData", envir = environment())
    df_Training <- SimulatedPhenotypeData[SimulatedPhenotypeData$Cohort == "Training", ]
    df_Training$ID <- seq_len(nrow(df_Training))
    .SOMLayerModels$model <- suppressMessages(suppressWarnings(
      CreateClusterModel_SOM_MClust(df_Training, paste0("Var", 1:4),
        id_var = "ID", method = "finalize", final_model = 1, final_k = 3,
        som_xdim = 6, som_ydim = 6)))
  }
  .SOMLayerModels$model
}

SOMPointLayer <- function(plot) {
  Filter(function(layer) inherits(layer$geom, "GeomPoint"), plot$layers)[[1]]
}

test_that("existing fills retain their layers and None has no fill guide", {
  model <- SOMLayerModel()
  for (fill in c("Cluster", "Boundary", "Var1")) {
    plot <- PlotSOMMap(model, fill = fill)
    expect_s3_class(plot, "ggplot")
    expect_length(plot$layers, 2L)
    expect_s3_class(plot$layers[[1]]$geom, "GeomPolygon")
    expect_s3_class(plot$layers[[2]]$geom, "GeomSegment")
  }
  plot <- PlotSOMMap(model, fill = "None")
  expect_s3_class(plot, "ggplot")
  expect_identical(plot$scales$get_scales("fill")$guide, "none")
  expect_true(all(ggplot2::ggplot_build(plot)$data[[1]]$fill == "grey90"))
})

test_that("radars close each profile and respect spoke order and scaling", {
  model <- SOMLayerModel()
  plot <- PlotSOMMap(model, fill = "None", glyph = "Radar")
  expect_length(plot$layers, 3L)
  layer <- plot$layers[[3]]
  expect_s3_class(layer$geom, "GeomPolygon")
  profiles <- split(layer$data, layer$data$NodeID)
  expect_length(profiles, 36L)
  expect_true(all(vapply(profiles, function(df_Profile) {
    nrow(df_Profile) == 5L &&
      all(df_Profile[1, c("x", "y")] == df_Profile[5, c("x", "y")])
  }, logical(1))))
  subset <- PlotSOMMap(model, glyph = "Radar", glyph_variables = c("Z_Var3", "Var1", "Var2"))
  expect_equal(nrow(subset$layers[[3]]$data), 36L * 4L)
  pts <- model$ModelInfo_SOM$som_grid$pts
  df_Radar <- layer$data
  radius <- sqrt((df_Radar$x - pts[df_Radar$NodeID, 1])^2 +
    (df_Radar$y - pts[df_Radar$NodeID, 2])^2) / 0.45
  expect_equal(range(radius), c(0.1, 1))
  expect_true(all(df_Radar$x[df_Radar$Spoke == 1] == pts[df_Radar$NodeID[df_Radar$Spoke == 1], 1]))
  expect_error(PlotSOMMap(model, glyph = "Radar", glyph_variables = "bad"), "glyph_variables.*bad")
  expect_identical(plot$labels$title, "SOM node profiles")
  expect_s3_class(ggplot2::ggplotGrob(plot), "gtable")
  expect_s3_class(ggplot2::ggplotGrob(PlotSOMMap(model, glyph = "Radar", glyph_colour = "black")), "gtable")
})

test_that("individual jitter is bounded, reproducible and preserves RNG state", {
  model <- SOMLayerModel()
  set.seed(42)
  before <- .Random.seed
  plot <- PlotSOMMap(model, fill = "None", points = TRUE)
  expect_identical(.Random.seed, before)
  layer <- SOMPointLayer(plot)
  expect_equal(nrow(layer$data), sum(!is.na(model$DataWithClusters$SOM_Node)))
  expect_identical(layer$data, SOMPointLayer(PlotSOMMap(model, points = TRUE))$data)
  expect_false(identical(layer$data$.SOMX,
    SOMPointLayer(PlotSOMMap(model, points = TRUE, seed = 7))$data$.SOMX))
  expect_true(all(sqrt(layer$data$.SOMJitterX^2 + layer$data$.SOMJitterY^2) <= 0.3))
  expect_identical(plot$labels$title, "Individuals on the SOM")
  expect_s3_class(ggplot2::ggplotGrob(plot), "gtable")
  expect_identical(.Random.seed, before)
  .WithClusterSeed(1, {
    rm(".Random.seed", envir = globalenv())
    PlotSOMMap(model, points = TRUE)
    expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  })
  expect_identical(.Random.seed, before)
  df_Points <- model$DataWithClusters[1:3, ]
  df_Points$SOM_Node[1] <- NA_integer_
  expect_message(plot <- PlotSOMMap(model, points = TRUE, data = df_Points), "Dropped 1 rows")
  expect_equal(nrow(SOMPointLayer(plot)$data), 2L)
  df_Points$SOM_Node[2] <- 99L
  expect_error(PlotSOMMap(model, points = TRUE, data = df_Points[-1, ]), "valid node IDs")
})

test_that("point colours and alpha support columns and literal settings", {
  model <- SOMLayerModel()
  df_Points <- model$DataWithClusters
  df_Points$Group <- factor(rep(c("A", "B"), length.out = nrow(df_Points)))
  df_Points$Score <- seq_len(nrow(df_Points)) / nrow(df_Points)
  df_Points$Flag <- df_Points$Group == "A"
  df_Points$black <- df_Points$Group
  for (colour in c("Group", "Score", "Flag", "black", "red")) {
    for (alpha in list(0.4, "Score")) {
      plot <- PlotSOMMap(model, fill = "None", glyph = "Radar", points = TRUE,
        data = df_Points, point_colour = colour, point_alpha = alpha,
        highlight_nodes = 1)
      built <- ggplot2::ggplot_build(plot)
      expect_equal(nrow(built$data[[4]]), nrow(df_Points))
      expect_s3_class(utils::tail(plot$layers, 1)[[1]]$geom, "GeomPolygon")
      expect_false(any(c("subtitle", "caption") %in% names(plot$labels)))
      if (colour == "Score") expect_false(plot$scales$get_scales("colour")$is_discrete())
      if (colour == "black") expect_true(plot$scales$get_scales("colour")$is_discrete())
      if (colour == "red") expect_true(all(built$data[[4]]$colour == "red"))
      if (is.numeric(alpha)) expect_true(all(built$data[[4]]$alpha == alpha)) else
        expect_equal(range(built$data[[4]]$alpha), c(0.1, 1))
    }
  }
  expect_error(PlotSOMMap(model, points = TRUE, data = df_Points, point_alpha = "Group"), "must be numeric")
})

test_that("extra point data joins by ID without expanding or reordering rows", {
  model <- SOMLayerModel()
  attr(model$DataWithClusters$Var1, "label") <- "Clinical score"
  df_Extra <- data.frame(ID = rev(model$DataWithClusters$ID), Outcome = seq_len(nrow(model$DataWithClusters)))
  expect_message(plot <- PlotSOMMap(model, points = TRUE, data = df_Extra,
    point_colour = "Outcome"), "0 unmatched.*0 records added")
  df_Points <- SOMPointLayer(plot)$data
  expect_identical(df_Points$ID, df_Extra$ID)
  expect_equal(df_Points$SOM_Node, rev(model$DataWithClusters$SOM_Node))
  expect_s3_class(ggplot2::ggplotGrob(plot), "gtable")
  labelled <- suppressMessages(PlotSOMMap(model, points = TRUE, data = df_Extra,
    point_colour = "Var1"))
  expect_identical(labelled$scales$get_scales("colour")$name, "Clinical score")
  model$DataWithClusters$ID[2] <- model$DataWithClusters$ID[1]
  expect_error(PlotSOMMap(model, points = TRUE, data = df_Extra), "duplicated keys")
})

test_that("fitted and projected objects expose static maps on the frozen grid", {
  model <- SOMLayerModel()
  expect_s3_class(model$ModelInfo_SOM$plots$Circular_static, "ggplot")
  expect_s3_class(model$ModelInfo_SOM$plots$Cloud_static, "ggplot")
  df_Projection <- EmbeddedTestData("Projection", paste0("Var", 1:4))
  df_Projection$ID <- seq_len(nrow(df_Projection))
  projected <- suppressMessages(suppressWarnings(ProjectCluster(model, data = df_Projection)))
  expect_s3_class(projected, "Project_SOMClust")
  expect_s3_class(projected$ProjectionFit$plots$Circular_static, "ggplot")
  expect_s3_class(projected$ProjectionFit$plots$Cloud_static, "ggplot")
  plot <- PlotSOMMap(projected, fill = "None", glyph = "Radar", points = TRUE,
    point_colour = "NoveltyP", point_alpha = "NoveltyP")
  expect_equal(nrow(SOMPointLayer(plot)$data), sum(!is.na(projected$DataWithClusters$SOM_Node)))
  expect_equal(plot$data[, c("x", "y")], PlotSOMMap(model)$data[, c("x", "y")])
  expect_s3_class(ggplot2::ggplotGrob(plot), "gtable")
})

test_that("numeric cluster points use the same discrete palette as nodes", {
  model <- SOMLayerModel()
  stored <- model$ModelInfo_SOM$plots$Cloud_static
  expect_true(stored$scales$get_scales("colour")$is_discrete())
  model$DataWithClusters$Cluster <- as.numeric(as.character(model$DataWithClusters$Cluster))
  plots <- list(.SOMMapStaticPlots(model)$Cloud_static, PlotSOMMap(model, points = TRUE))
  for (plot in plots) {
    colour <- plot$scales$get_scales("colour")
    expect_true(colour$is_discrete())
    built <- ggplot2::ggplot_build(plot)
    point_colours <- built$plot$scales$get_scales("colour")
    node_colours <- ggplot2::ggplot_build(PlotSOMMap(model))$plot$scales$get_scales("fill")
    cluster_levels <- levels(SOMPointLayer(plot)$data$Cluster)
    expect_length(cluster_levels, length(unique(stats::na.omit(model$DataWithClusters$Cluster))))
    expect_equal(point_colours$map(cluster_levels), node_colours$map(cluster_levels))
  }
  model$ClusterVariableName <- "GroupID"
  model$DataWithClusters$GroupID <- model$DataWithClusters$Cluster
  expect_true(PlotSOMMap(model, points = TRUE, point_colour = "GroupID")$scales$get_scales("colour")$is_discrete())
  expect_s3_class(ggplot2::ggplot_build(PlotSOMMap(model, glyph = "Radar", glyph_colour = "GroupID")), "ggplot_built")
})
