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
    plot <- SOM_PlotMap(model, fill = fill)
    expect_s3_class(plot, "ggplot")
    expect_length(plot$layers, 2L)
    expect_s3_class(plot$layers[[1]]$geom, "GeomPolygon")
    expect_s3_class(plot$layers[[2]]$geom, "GeomSegment")
  }
  plot <- SOM_PlotMap(model, fill = "None")
  expect_s3_class(plot, "ggplot")
  expect_identical(plot$scales$get_scales("fill")$guide, "none")
  expect_true(all(ggplot2::ggplot_build(plot)$data[[1]]$fill == "grey90"))
})

test_that("circular radars draw closed sectors with scaled radii", {
  model <- SOMLayerModel()
  plot <- SOM_PlotMap(model, fill = "None", glyph = "Radar")
  expect_length(plot$layers, 3L)
  layer <- plot$layers[[3]]
  expect_s3_class(layer$geom, "GeomPolygon")
  expect_identical(rlang::get_expr(layer$mapping$fill), quote(.data$Variable))
  sectors <- split(layer$data, layer$data$GlyphID)
  expect_length(sectors, 36L * 4L)
  pts <- model$ModelInfo_SOM$som_grid$pts
  expect_true(all(vapply(sectors, function(df_Sector) {
    node <- df_Sector$NodeID[1]
    all(df_Sector[1, c("x", "y")] == df_Sector[nrow(df_Sector), c("x", "y")]) &&
      df_Sector$x[1] == pts[node, 1] && df_Sector$y[1] == pts[node, 2]
  }, logical(1))))
  for (variable in levels(layer$data$Variable)) {
    df_Arc <- layer$data[layer$data$Variable == variable, ]
    radius <- sqrt((df_Arc$x - pts[df_Arc$NodeID, 1])^2 +
      (df_Arc$y - pts[df_Arc$NodeID, 2])^2) / 0.45
    expect_equal(range(radius[radius > 1e-10]), c(0.1, 1))
  }
  df_First <- sectors[[1]][-c(1, nrow(sectors[[1]])), ]
  angles <- atan2(df_First$x - pts[1, 1], df_First$y - pts[1, 2])
  expect_equal(range(angles), c(-pi / 4, pi / 4))
  expect_identical(layer$aes_params$colour, "white")
  expect_identical(plot$labels$title, "SOM node profiles")
  expect_error(SOM_PlotMap(model, glyph = "Radar", glyph_variables = "bad"), "glyph_variables.*bad")

  subset <- SOM_PlotMap(model, glyph = "Radar", glyph_variables = c("Z_Var3", "Var1", "Var2"))
  expect_length(unique(subset$layers[[3]]$data$GlyphID), 36L * 3L)
  expect_identical(levels(subset$layers[[3]]$data$Variable), c("Var3", "Var1", "Var2"))
  for (variables in list("Var1", c("Var1", "Var2"))) {
    small <- SOM_PlotMap(model, glyph = "Radar", glyph_variables = variables)
    df_Sector <- small$layers[[3]]$data
    df_Sector <- df_Sector[df_Sector$GlyphID == 1, ]
    area <- abs(sum(utils::head(df_Sector$x, -1) * utils::tail(df_Sector$y, -1) -
      utils::tail(df_Sector$x, -1) * utils::head(df_Sector$y, -1))) / 2
    expect_gt(area, 0)
    expect_s3_class(ggplot2::ggplotGrob(small), "gtable")
  }
  parts <- .SOMMapModelParts(model, "SOM_PlotMap")
  parts$codes[, 1] <- 7
  df_Constant <- .SOMMapRadar(parts, 1L, "Var1")
  radius <- sqrt((df_Constant$x - pts[df_Constant$NodeID, 1])^2 +
    (df_Constant$y - pts[df_Constant$NodeID, 2])^2)
  expect_equal(range(radius[radius > 1e-10]), rep(0.45 * 0.55, 2))
})

test_that("variable wedges and numeric cluster backgrounds have independent legends", {
  model <- SOMLayerModel()
  model$ModelFit$node$Cluster <- as.integer(as.character(model$ModelFit$node$Cluster))
  vars_Glyph <- c("Var3", "Var1", "Var2")
  model$Specification$variable_labels <- c(Var1 = "Clinical score", Var2 = "Biomarker", Var3 = "Symptom score")
  plot <- SOM_PlotMap(model, fill = "Cluster", glyph = "Radar",
    glyph_variables = c("Z_Var3", "Var1", "Var2"), glyph_alpha = 0.4, glyph_linewidth = 0.7)
  variable_scale <- plot$scales$get_scales("fill")
  expect_identical(variable_scale$name, "Variable")
  expect_identical(variable_scale$get_limits(), vars_Glyph)
  expect_identical(as.character(variable_scale$get_labels()), c("Symptom score", "Clinical score", "Biomarker"))
  expect_length(unique(variable_scale$map(vars_Glyph)), 3L)
  expect_equal(unname(variable_scale$map(vars_Glyph)),
    unname(.SciDataNamedValues(model$vars_used)[vars_Glyph]))
  background_scales <- Filter(function(scale) identical(scale$name, "Cluster"), plot$scales$scales)
  expect_length(background_scales, 1L)
  expect_true(background_scales[[1]]$is_discrete())
  built <- ggplot2::ggplot_build(plot)
  expect_equal(built$data[[1]]$fill, ggplot2::ggplot_build(SOM_PlotMap(model))$data[[1]]$fill)
  expect_true(all(built$data[[3]]$alpha == 0.4))
  expect_true(all(built$data[[3]]$linewidth == 0.7))
  grob <- ggplot2::ggplotGrob(plot)
  boxes <- grob$grobs[grepl("^guide-box", grob$layout$name)]
  n_guides <- sum(vapply(boxes, function(box) {
    if (inherits(box, "gtable")) sum(box$layout$name == "guides") else 0L
  }, integer(1)))
  expect_equal(n_guides, 2L)
  expect_s3_class(ggplot2::ggplotGrob(SOM_PlotMap(model, glyph = "Radar", glyph_colour = "Cluster")), "gtable")
  expect_s3_class(ggplot2::ggplotGrob(SOM_PlotMap(model, glyph = "Radar", glyph_colour = "black")), "gtable")

  plain <- SOM_PlotMap(model, fill = "None", glyph = "Radar")
  expect_equal(plain$scales$get_scales("fill")$map(vars_Glyph), variable_scale$map(vars_Glyph))
  expect_s3_class(ggplot2::ggplotGrob(plain), "gtable")
  model$Specification$variable_labels <- c(Var1 = "")
  attr(model$DataWithClusters$Var1, "label") <- "Column label"
  attr(model$DataWithClusters$Var2, "label") <- NULL
  fallback <- SOM_PlotMap(model, glyph = "Radar", glyph_variables = c("Var1", "Var2"))
  expect_identical(as.character(fallback$scales$get_scales("fill")$get_labels()), c("Column label", "Var2"))
})

test_that("individual jitter is bounded, reproducible and preserves RNG state", {
  model <- SOMLayerModel()
  set.seed(42)
  before <- .Random.seed
  plot <- SOM_PlotMap(model, fill = "None", points = TRUE)
  expect_identical(.Random.seed, before)
  layer <- SOMPointLayer(plot)
  expect_equal(nrow(layer$data), sum(!is.na(model$DataWithClusters$SOM_Node)))
  expect_identical(layer$data, SOMPointLayer(SOM_PlotMap(model, points = TRUE))$data)
  expect_false(identical(layer$data$.SOMX,
    SOMPointLayer(SOM_PlotMap(model, points = TRUE, seed = 7))$data$.SOMX))
  expect_true(all(sqrt(layer$data$.SOMJitterX^2 + layer$data$.SOMJitterY^2) <= 0.3))
  expect_identical(plot$labels$title, "Individuals on the SOM")
  expect_s3_class(ggplot2::ggplotGrob(plot), "gtable")
  expect_identical(.Random.seed, before)
  .WithClusterSeed(1, {
    rm(".Random.seed", envir = globalenv())
    SOM_PlotMap(model, points = TRUE)
    expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  })
  expect_identical(.Random.seed, before)
  df_Points <- model$DataWithClusters[1:3, ]
  df_Points$SOM_Node[1] <- NA_integer_
  expect_message(plot <- SOM_PlotMap(model, points = TRUE, data = df_Points), "Dropped 1 rows")
  expect_equal(nrow(SOMPointLayer(plot)$data), 2L)
  df_Points$SOM_Node[2] <- 99L
  expect_error(SOM_PlotMap(model, points = TRUE, data = df_Points[-1, ]), "valid node IDs")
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
      plot <- SOM_PlotMap(model, fill = "None", glyph = "Radar", points = TRUE,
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
  expect_error(SOM_PlotMap(model, points = TRUE, data = df_Points, point_alpha = "Group"), "must be numeric")
})

test_that("extra point data joins by ID without expanding or reordering rows", {
  model <- SOMLayerModel()
  attr(model$DataWithClusters$Var1, "label") <- "Clinical score"
  df_Extra <- data.frame(ID = rev(model$DataWithClusters$ID), Outcome = seq_len(nrow(model$DataWithClusters)))
  expect_message(plot <- SOM_PlotMap(model, points = TRUE, data = df_Extra,
    point_colour = "Outcome"), "0 unmatched.*0 records added")
  df_Points <- SOMPointLayer(plot)$data
  expect_identical(df_Points$ID, df_Extra$ID)
  expect_equal(df_Points$SOM_Node, rev(model$DataWithClusters$SOM_Node))
  expect_s3_class(ggplot2::ggplotGrob(plot), "gtable")
  labelled <- suppressMessages(SOM_PlotMap(model, points = TRUE, data = df_Extra,
    point_colour = "Var1"))
  expect_identical(labelled$scales$get_scales("colour")$name, "Clinical score")
  model$DataWithClusters$ID[2] <- model$DataWithClusters$ID[1]
  expect_error(SOM_PlotMap(model, points = TRUE, data = df_Extra), "duplicated keys")
})

test_that("fitted and projected objects expose static maps on the frozen grid", {
  model <- SOMLayerModel()
  expect_s3_class(model$ModelInfo_SOM$plots$Circular_static, "ggplot")
  circular <- model$ModelInfo_SOM$plots$Circular_static
  expect_identical(rlang::get_expr(circular$layers[[3]]$mapping$fill), quote(.data$Variable))
  expect_identical(circular$scales$get_scales("fill")$get_limits(), model$vars_used)
  expect_s3_class(model$ModelInfo_SOM$plots$Cloud_static, "ggplot")
  df_Projection <- EmbeddedTestData("Projection", paste0("Var", 1:4))
  df_Projection$ID <- seq_len(nrow(df_Projection))
  projected <- suppressMessages(suppressWarnings(Cluster_Project(model, data = df_Projection)))
  expect_s3_class(projected, "Project_SOMClust")
  expect_s3_class(projected$ProjectionFit$plots$Circular_static, "ggplot")
  expect_identical(projected$ProjectionFit$plots$Circular_static$scales$get_scales("fill")$name, "Variable")
  expect_s3_class(projected$ProjectionFit$plots$Cloud_static, "ggplot")
  plot <- SOM_PlotMap(projected, fill = "None", glyph = "Radar", points = TRUE,
    point_colour = "NoveltyP", point_alpha = "NoveltyP")
  expect_equal(nrow(SOMPointLayer(plot)$data), sum(!is.na(projected$DataWithClusters$SOM_Node)))
  expect_equal(plot$data[, c("x", "y")], SOM_PlotMap(model)$data[, c("x", "y")])
  expect_s3_class(ggplot2::ggplotGrob(plot), "gtable")
})

test_that("numeric cluster points use the same discrete palette as nodes", {
  model <- SOMLayerModel()
  stored <- model$ModelInfo_SOM$plots$Cloud_static
  expect_true(stored$scales$get_scales("colour")$is_discrete())
  model$DataWithClusters$Cluster <- as.numeric(as.character(model$DataWithClusters$Cluster))
  plots <- list(.SOMMapStaticPlots(model)$Cloud_static, SOM_PlotMap(model, points = TRUE))
  for (plot in plots) {
    colour <- plot$scales$get_scales("colour")
    expect_true(colour$is_discrete())
    built <- ggplot2::ggplot_build(plot)
    point_colours <- built$plot$scales$get_scales("colour")
    node_colours <- ggplot2::ggplot_build(SOM_PlotMap(model))$plot$scales$get_scales("fill")
    cluster_levels <- levels(SOMPointLayer(plot)$data$Cluster)
    expect_length(cluster_levels, length(unique(stats::na.omit(model$DataWithClusters$Cluster))))
    expect_equal(point_colours$map(cluster_levels), node_colours$map(cluster_levels))
  }
  model$ClusterVariableName <- "GroupID"
  model$DataWithClusters$GroupID <- model$DataWithClusters$Cluster
  expect_true(SOM_PlotMap(model, points = TRUE, point_colour = "GroupID")$scales$get_scales("colour")$is_discrete())
  expect_s3_class(ggplot2::ggplot_build(SOM_PlotMap(model, glyph = "Radar", glyph_colour = "GroupID")), "ggplot_built")
})
