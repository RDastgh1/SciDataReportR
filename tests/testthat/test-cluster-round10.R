Round10Model <- function(id = FALSE, auto = FALSE) {
  df_Input <- EmbeddedTestData()[1:160, ]
  for (j in seq_along(df_Input)) attr(df_Input[[j]], "label") <- paste("Measurement", j)
  df_Input$Key <- rep(seq_len(80), 2)
  df_Input$Key[2] <- NA_integer_
  df_Input$Var2[3] <- NA_real_
  rownames(df_Input) <- paste0("row", seq_len(nrow(df_Input)))
  args <- list(data = df_Input, variables = paste0("Var", 1:3), method = "finalize",
    final_k = 2L, final_model = 1L, som_epochs = 5L, Relabel = FALSE)
  if (id) args$id_var <- "Key"
  if (auto) args$grid_screen_args <- list(sides = 3:4, refits = 2L,
    max_nodes = 16L, max_empty_prop = 1, max_one_person_prop = 1) else {
    args$som_xdim <- args$som_ydim <- 5L
  }
  suppressWarnings(suppressMessages(do.call(CreateClusterModel_SOM_MClust, args)))
}

test_that("mixture penalties use the actual fitted parameter count for all covariance models", {
  set.seed(35)
  df_Input <- as.data.frame(matrix(rnorm(600), 200, 3))
  df_Input[101:200, ] <- df_Input[101:200, ] + 5
  for (model in c(1L, 2L, 3L, 6L)) {
    fit <- SciDataReportR:::.FitTidyLPAMclust(df_Input, 2L, model, nboot = 0L)
    backend <- fit[[1]]$model
    table <- tidyLPA::get_fit(fit)
    expect_equal(table$parameters, backend$df)
    expect_equal(table$parameters, SciDataReportR:::.SOMMclustParameterCount(model, 3L, 2L))
    expect_equal(table$AIC, -2 * backend$loglik + 2 * backend$df)
    expect_equal(table$BIC, -backend$bic)
    expect_equal(table$CAIC, -2 * backend$loglik + backend$df * (log(backend$n) + 1))
    expect_equal(table$KIC, -2 * backend$loglik + 3 * (backend$df + 1))
    expect_equal(table$SABIC, -2 * backend$loglik + backend$df * log((backend$n + 2) / 24))
    expect_equal(table$ICL, table$BIC - 2 * sum(log(apply(backend$z, 1, max) + 1e-12)), tolerance = 1e-8)
  }
})

test_that("public training distances, identifiers, labels and projection schemas are unambiguous", {
  model <- Round10Model(id = TRUE)
  people <- model$DataWithClusters
  expect_null(people$.row_id)
  expect_null(people$SOM_Distance)
  expect_true(all(c("SOM_Distance_CrossFit", "SOM_Distance_Training", "Top_Distance_Label") %in% names(people)))
  expect_identical(rownames(people), as.character(seq_len(nrow(people))))
  expect_type(people$SOM_Node, "integer")
  expect_identical(people$Top_Distance_Label,
    unname(model$Specification$variable_labels[people$Top_Distance_Variable]))
  table <- model$ModelInfo_MClust$fit_table
  expect_false(any(c("parameters", "n", "prob_min", "prob_max", "WeightedParameterCount") %in% names(table)))
  for (column in c("MixtureParameters", "MixtureNodes", "MinProfileParticipantN")) expect_type(table[[column]], "integer")
  df_New <- people[1:5, c("Key", paste0("Var", 1:3))]
  for (column in paste0("Var", 1:3)) attr(df_New[[column]], "label") <- NULL
  for (column in paste0("Var", 1:3)) attr(model$DataWithClusters[[column]], "label") <- NULL
  projected <- suppressWarnings(suppressMessages(Cluster_Project(model, df_New, benchmark_resamples = 5L)))
  expect_null(projected$DataWithClusters$.row_id)
  expect_identical(projected$DataWithClusters$Key, df_New$Key)
  expect_identical(rownames(projected$DataWithClusters), as.character(1:5))
  expect_type(projected$DataWithClusters$SOM_Node, "integer")
  drift <- projected$ProjectionFit$variable_drift
  expect_identical(drift$Label, unname(model$Specification$variable_labels[drift$Variable]))
  expect_true(all(c("SqResidualRatio", "ShareOfExcess", "MedianSqResidualRatio") %in% names(drift)))
  expect_false(any(grepl("_", names(drift))))
  expect_named(projected$ProjectionFit$boundary_threshold_grid, c("Margin", "Entropy", "BoundaryPct"))
  expect_type(projected$ProjectionFit$by_cluster$N, "integer")
  expect_type(projected$ProjectionFit$node$NodeID, "integer")
  expect_type(projected$ProjectionFit$summary$N, "integer")
  expect_type(projected$ProjectionFit$summary$OutOf, "integer")
  expect_named(projected$ProjectionFit$summary, c("Metric", "Value", "N", "OutOf", "Note"))
  for (column in c("CandidateN", "MemberN", "RecurringCandidateN", "RecurringMemberN"))
    expect_type(projected$ProjectionFit$groups$screen_sensitivity[[column]], "integer")
  expect_true("GroupScreenAlpha" %in% names(projected$ProjectionFit$groups$screen_sensitivity))
  expect_identical(projected$ProjectionFit$residuals$Key, df_New$Key)
  expect_equal(nrow(projected$ProjectionFit$residuals), 5L)
  labelled <- SOM_PlotSoftMembership(projected, color_by = "Var1")
  expect_identical(labelled$plots$Polygon$scales$get_scales("colour")$name, "Measurement 1")
  df_Unmapped <- df_New
  df_Unmapped[paste0("Var", 1:3)] <- NA_real_
  unmapped <- suppressWarnings(suppressMessages(Cluster_Project(model, df_Unmapped, benchmark_resamples = 5L)))
  expect_identical(unmapped$ProjectionFit$summary$Metric, projected$ProjectionFit$summary$Metric)
  expect_identical(unmapped$ProjectionFit$variable_drift$Label,
    unname(model$Specification$variable_labels[unmapped$ProjectionFit$variable_drift$Variable]))
  no_id <- Round10Model()
  expect_type(no_id$DataWithClusters$.row_id, "integer")
})

test_that("summary residual slots and caveat notes align across cohorts", {
  people <- data.frame(SOM_Node = 1L, Cluster = 1L, NoveltyP = .12345)
  object <- list(DataWithClusters = people, ProjectionFit = list(variable_drift =
    data.frame(Variable = c("a", "b", "c"), Label = c("First", "Second", "Third"),
      share_of_excess = c(1, 0, 0), excess_sq_residual = c(1, -2, 0)),
    cohort_shift = data.frame(Test = "Cluster prevalence", EffectName = "Cluster prevalence (Jensen-Shannon divergence)"),
    cohort_verdict = paste0("Cluster prevalence = 0.071 [no-shift 0.000, 0.016]; ",
      "cluster prevalence has no valid P value; excludes map and mixture training uncertainty and is too narrow")))
  summary <- SciDataReportR:::.ClusterProjectionSnapshot(object)
  rows <- startsWith(summary$Metric, "Excess residual contribution")
  expect_identical(summary$Metric[rows], paste("Excess residual contribution", 1:3))
  expect_identical(summary$Value[rows], c("none", NA_character_, NA_character_))
  row <- summary[startsWith(summary$Metric, "Cohort shift:"), ]
  expect_identical(row$Value, "0.071 [no-shift 0.000, 0.016]")
  expect_match(row$Note, "no valid P value")
  object$ProjectionFit$variable_drift$excess_sq_residual <- c(1, 0, 0)
  other <- SciDataReportR:::.ClusterProjectionSnapshot(object)
  expect_identical(summary$Metric, other$Metric)
  expect_identical(other$Value[other$Metric == "Excess residual contribution 1"], "First: 100.0%")
})

test_that("single-column candidate plots have sizing metadata and no recommendation markers", {
  table <- data.frame(Classes = 2:3, Model = 1L, BIC = c(10, 8), AIC = c(8, 6),
    ICL = c(12, 10), Entropy = c(.8, .7), MeanMembershipProb = c(.8, .7),
    MinClusterMeanMembershipProb = c(.7, .6), BoundaryPct = c(.1, .2),
    MinProfileParticipantN = c(30L, 20L), MinProfileParticipantProportion = c(.3, .2), Eligible = c(TRUE, FALSE),
    Recommended = c(TRUE, FALSE), Flag_SmallCluster = c(FALSE, TRUE))
  plot <- SciDataReportR:::.SOMCandidateFitPlot(table)
  expect_equal(plot$facet$params$ncol, 1)
  expect_identical(attr(plot, "recommended_height"), 12)
  expect_false(any(vapply(plot$layers, function(layer) identical(layer$aes_params$shape, 21), logical(1))))
  expect_identical(plot$layers[[1]]$aes_params$alpha, 1)
  smallest <- plot$data[plot$data$Series == "MinProfileParticipantSharePct", ]
  expect_equal(smallest$Value, c(30, 20))
  expect_identical(as.character(smallest$Metric), rep("Smallest cluster (% of people)", 2))
  expect_identical(smallest$Shape, c(16, 1))
  expect_false(any(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomText"), logical(1))))
  expect_false(any(c("subtitle", "caption") %in% names(plot$labels)))
  expect_s3_class(ggplot2::ggplotGrob(plot), "gtable")
  plot <- Cluster_PlotFitReview(data.frame(Classes = 2:4, WSS = c(20, 10, 5), Recommended = c(FALSE, TRUE, FALSE)))
  expect_equal(plot$facet$params$ncol, 1)
  expect_true(is.numeric(attr(plot, "recommended_height")))
  expect_false(any(vapply(plot$layers, function(layer) identical(layer$aes_params$shape, 21), logical(1))))
})

test_that("screen shares retain their meaning and expose the plot on direct and embedded screens", {
  model <- Round10Model(auto = TRUE)
  screen <- model$ModelInfo_SOM$grid_screen
  expect_s3_class(screen$plots$screen, "ggplot")
  expect_s3_class(ggplot2::ggplotGrob(screen$plots$screen), "gtable")
  expect_type(screen$table$Nodes, "integer")
  shares <- c("EmptyNodeShare", "OnePersonNodeShare", "LowDensityNodeShare", "PeopleOnLowDensityShare",
    "SmoothedEmptyNodeShare", "SmoothedOnePersonNodeShare")
  expect_true(all(shares %in% names(screen$table)))
  for (column in shares) expect_true(all(screen$table[[column]] >= 0 & screen$table[[column]] <= 1))
  expect_true(all(paste0(shares[1:4], "_SD") %in% names(screen$table)))
  decision <- SOM_GridDecisionTable(screen)
  expect_true(all(grepl("^[0-9]+[.][0-9]%$", decision$Empty)))
  selected <- suppressWarnings(SOM_SelectGrid(screen))
  expect_s3_class(selected$plots$screen, "ggplot")
})

test_that("p-value scales and three-dimensional map views use frozen training people", {
  skip_if_not_installed("plotly")
  model <- Round10Model()
  plot <- SOM_PlotSoftMembership(model, color_by = "NoveltyP")
  expect_identical(plot$plots$Polygon$scales$get_scales("colour")$trans$name,
    scale_color_pvalue()$trans$name)
  expect_identical(plot$plots$ThresholdGrid$labels$title, "Boundary sensitivity to thresholds")
  expect_identical(plot$plots$ThresholdGrid$labels$x, "Boundary if margin below …")
  expect_false(any(vapply(plot$plots$Polygon$layers, function(layer) inherits(layer$geom, "GeomLabel"), logical(1))))
  expect_s3_class(ggplot2::ggplotGrob(plot$plots$Polygon), "gtable")
  expect_s3_class(SOM_PlotMap3D(model), "plotly")
  widget <- plotly::plotly_build(SOM_PlotMap3D(model, color_by = "NoveltyP"))
  expect_equal(length(widget$x$data[[2]]$x), nrow(model$ModelInfo_SOM$som_codes))
  edges <- SciDataReportR:::.SOMGridAdjacency(model$ModelInfo_SOM$som_grid$pts)
  expect_equal(sum(is.finite(widget$x$data[[1]]$x)), 2 * sum(edges & upper.tri(edges)))
  expect_equal(length(Filter(function(trace) identical(trace$name, "Training people"), widget$x$data)[[1]]$x), sum(!is.na(model$DataWithClusters$SOM_Node)))
  expect_true(isTRUE(Filter(function(trace) identical(trace$name, "Training people"), widget$x$data)[[1]]$marker$showscale))
})

test_that("all thirteen workflows export integer observed fit and projection counts", {
  df_Numeric <- EmbeddedTestData()[1:160, ]
  df_Categorical <- as.data.frame(lapply(df_Numeric, function(x) factor(cut(x,
    breaks = unique(stats::quantile(x, seq(0, 1, length.out = 4))), include.lowest = TRUE))))
  pipelines <- c("MClust", "KMeans", "PCA_MClust", "PCA_KMeans", "HDBSCAN", "Gower_PAM",
    "LatentClass", "MCA_MClust", "Hierarchical", "SOM_MClust", "SOM_KMeans", "SOM_Hierarchical", "SOM_HDBSCAN")
  for (pipeline in pipelines) {
    df_Input <- if (pipeline %in% c("LatentClass", "MCA_MClust", "Gower_PAM")) df_Categorical else df_Numeric
    args <- list(data = df_Input, variables = names(df_Input), method = "finalize")
    if (grepl("HDBSCAN", pipeline)) {
      args$final_minPts <- 2L
      args$final_cluster_selection_epsilon <- 0
    } else {
      args$final_k <- 2L
      if (grepl("MClust", pipeline)) args$final_model <- 1L
    }
    if (startsWith(pipeline, "SOM_")) args <- c(args, list(som_xdim = 5L, som_ydim = 5L,
      som_epochs = 5L, Relabel = FALSE))
    if (pipeline == "LatentClass") args$nrep <- 2L
    constructor <- get(paste0("CreateClusterModel_", pipeline), asNamespace("SciDataReportR"))
    model <- suppressWarnings(suppressMessages(do.call(constructor, args)))
    expect_identical(rownames(model$DataWithClusters), as.character(seq_len(nrow(df_Input))))
    info <- model[[switch(pipeline, SOM_MClust = "ModelInfo_MClust", SOM_HDBSCAN = "ModelInfo_HDBSCAN",
      SOM_KMeans = "ModelInfo_KMeans", SOM_Hierarchical = "ModelInfo_Hierarchical", SciDataReportR:::.ClusterNativeInfo(model))]]
    for (column in intersect(c("Classes", "MinClusterN", "MinProfileParticipantN", "MixtureNodes", "MixtureParameters"), names(info$fit_table)))
      expect_identical(typeof(info$fit_table[[column]]), "integer", info = paste(pipeline, column))
    projection_args <- list(object = model, data = df_Input[1:2, ])
    if (startsWith(pipeline, "SOM_")) projection_args$benchmark_resamples <- 5L
    projected <- suppressWarnings(suppressMessages(do.call(Cluster_Project, projection_args)))
    for (column in c("N", "OutOf")) expect_type(projected$ProjectionFit$summary[[column]], "integer")
    if ("N" %in% names(projected$ProjectionFit$by_cluster)) expect_type(projected$ProjectionFit$by_cluster$N, "integer")
    if (startsWith(pipeline, "SOM_")) {
      expect_type(model$DataWithClusters$SOM_Node, "integer")
      expect_type(projected$DataWithClusters$SOM_Node, "integer")
    }
  }
})


test_that("3D dependency/rank errors are clear and p-value-name detection is specific", {
  fn <- SOM_PlotMap3D
  environment(fn) <- list2env(list(requireNamespace = function(...) FALSE), parent = environment(fn))
  expect_error(fn(list()), "Package 'plotly' is required")
  expect_true(SciDataReportR:::.ClusterPValueColumn("AdjustedPValue"))
  expect_true(SciDataReportR:::.ClusterPValueColumn("p.value"))
  expect_false(SciDataReportR:::.ClusterPValueColumn("MembershipProbability"))
  expect_false(SciDataReportR:::.ClusterPValueColumn("SOM_Distance"))
  model <- Round10Model()
  model$DataWithClusters$AdjustedPValue <- model$DataWithClusters$NoveltyP
  plots <- SOM_PlotSoftMembership(model, color_by = "AdjustedPValue")
  expect_identical(plots$plots$Polygon$scales$get_scales("colour")$trans$name,
    scale_color_pvalue()$trans$name)
  plots <- SOM_PlotSoftMembership(model, color_by = "SOM_Distance_CrossFit")
  expect_identical(plots$plots$Polygon$scales$get_scales("colour")$trans$name, "identity")
  skip_if_not_installed("plotly")
  model$ZScoreObject$ZScores <- model$ZScoreObject$ZScores[, 1:2, drop = FALSE]
  expect_error(SOM_PlotMap3D(model), "Three independent training components")
})


test_that("3D maps show occupancy, hover diagnostics and projected people in training PCs", {
  skip_if_not_installed("plotly")
  model <- Round10Model(id = TRUE)
  df_Projection <- EmbeddedTestData("Projection")[1:8, ]
  df_Projection$Key <- paste0("id_", seq_len(nrow(df_Projection)))
  df_Projection$Var1[2] <- NA_real_
  projected <- suppressMessages(suppressWarnings(Cluster_Project(model, df_Projection,
    benchmark_resamples = 5L)))
  before <- projected$DataWithClusters
  for (object in list(model, projected)) for (color_by in c("Cluster", "NoveltyP")) {
    widget <- suppressMessages(plotly::plotly_build(SOM_PlotMap3D(object, color_by = color_by)))
    nodes <- widget$x$data[[2]]
    people <- object$DataWithClusters
    occupancy <- tabulate(people$SOM_Node, nrow(model$ModelInfo_SOM$som_codes))
    expect_equal(as.numeric(nodes$marker$size), 6 + 3 * sqrt(occupancy))
    expect_gt(length(unique(nodes$marker$color)), 1L)
    expect_match(nodes$text[1], "Node: 1<br>People: [0-9]+<br>Cluster: [0-9]+")
    # Projected people are split into one trace per DistanceFit level
    cohort <- Filter(function(trace) if (inherits(object, "Project_SOMClust"))
      grepl("^Typical \\(n = ", trace$name) else identical(trace$name, "Training people"), widget$x$data)[[1]]
    expect_match(cohort$text[1], "ID: .*<br>Cluster: .*<br>MembershipProbability: .*<br>NoveltyP:")
    # Training people small and faint; projected people larger so shapes show
    if (inherits(object, "Project_SOMClust")) {
      expect_equal(cohort$marker$size, 3)
      expect_gt(cohort$marker$opacity, .5)
      expect_match(cohort$text[1], "DistanceFit:")
    } else {
      expect_equal(cohort$marker$size, 2)
      expect_lt(cohort$marker$opacity, .5)
    }
    title <- widget$x$layout$title
    expect_match(if (is.list(title)) title$text else title, "SOM map with")
  }
  training_plot <- suppressMessages(plotly::plotly_build(SOM_PlotMap3D(model, "NoveltyP")))
  projected_plot <- suppressMessages(plotly::plotly_build(SOM_PlotMap3D(projected, "NoveltyP")))
  projected_people <- Filter(function(trace) grepl("^Typical \\(n = ", trace$name), projected_plot$x$data)[[1]]
  expect_identical(projected_plot$x$data[[2]]$x, training_plot$x$data[[2]]$x)
  expect_identical(projected_plot$x$data[[2]]$y, training_plot$x$data[[2]]$y)
  expect_identical(projected_plot$x$data[[2]]$z, training_plot$x$data[[2]]$z)
  zmat <- SciDataReportR:::.SOMTrainingMatrix(model)
  zmat <- zmat[rowSums(!is.finite(zmat)) == 0L, , drop = FALSE]
  pca <- stats::prcomp(zmat, center = TRUE, scale. = FALSE, rank. = 3L)
  nodes <- projected$DataWithClusters$SOM_Node
  mapped <- !is.na(nodes) & stats::complete.cases(projected$ProjectionFit$residuals[, paste0("Resid_", model$vars_used), drop = FALSE])
  values <- as.matrix(projected$ProjectionFit$residuals[mapped,
    paste0("Resid_", model$vars_used), drop = FALSE]) +
    model$ModelInfo_SOM$som_codes[nodes[mapped], , drop = FALSE]
  expected <- sweep(values, 2, pca$center, "-") %*% pca$rotation[, 1:3, drop = FALSE]
  for (axis in 1:3) {
    actual <- as.numeric(projected_people[[c("x", "y", "z")[[axis]]]])
    sign <- if (sum(actual * expected[, axis]) < 0) -1 else 1
    expect_equal(actual, sign * expected[, axis], ignore_attr = TRUE)
    training_expected <- predict(pca, newdata = zmat)[, axis]
    actual_training <- as.numeric(Filter(function(trace) identical(trace$name, "Training people"), training_plot$x$data)[[1]][[c("x", "y", "z")[[axis]]]])
    expect_equal(actual_training, sign * training_expected, ignore_attr = TRUE)
    node_expected <- predict(pca, newdata = model$ModelInfo_SOM$som_codes)[, axis]
    expect_equal(as.numeric(projected_plot$x$data[[2]][[c("x", "y", "z")[[axis]]]]),
      sign * node_expected, ignore_attr = TRUE)
  }
  expect_match(projected_people$text[1], "ID: id_1<br>", fixed = TRUE)
  expect_identical(projected$DataWithClusters, before)
})


test_that("3D projections omit training rows and use a single link trace", {
  skip_if_not_installed("plotly")
  model <- Round10Model(id = TRUE)
  data <- EmbeddedTestData("Projection")[1:6, ]
  data$Var1[3] <- NA_real_
  projected <- suppressWarnings(suppressMessages(Cluster_Project(model, data, benchmark_resamples = 5L)))
  before <- projected
  widget <- suppressMessages(plotly::plotly_build(SOM_PlotMap3D(projected, show_links = TRUE)))
  traces <- widget$x$data
  GetTrace <- function(name) Filter(function(trace) identical(trace$name, name), traces)[[1]]
  expect_false(any(vapply(traces, function(trace) identical(trace$name, "Training people"), logical(1))))
  links <- Filter(function(trace) identical(trace$name, "Links"), traces)
  expect_length(links, 1L)
  visible <- !is.na(projected$DataWithClusters$SOM_Node) & stats::complete.cases(data[, model$vars_used, drop = FALSE])
  n <- sum(visible)
  expect_equal(length(links[[1]]$x), 3L * n - 1L)
  expect_equal(sum(is.na(links[[1]]$x)) + 1L, n)
  people_traces <- Filter(function(trace) startsWith(as.character(trace$legendgroup %||% ""), "fit-"), traces)
  people_x <- unlist(lapply(people_traces, function(trace) as.numeric(trace$x)))
  expect_setequal(people_x[is.finite(people_x)], as.numeric(links[[1]]$x[seq.int(1L, length(links[[1]]$x), by = 3L)]))
  node_index <- projected$DataWithClusters$SOM_Node[visible]
  expect_equal(as.numeric(GetTrace("Nodes")$x[node_index]), as.numeric(links[[1]]$x[seq.int(2L, length(links[[1]]$x), by = 3L)]))
  expect_match(tail(vapply(traces, `[[`, character(1), "name"), 1), "^Outlier \\(n = ")
  hidden <- suppressMessages(plotly::plotly_build(SOM_PlotMap3D(projected, show_training = FALSE)))
  expect_false(any(vapply(hidden$x$data, function(trace) trace$name %in% c("Training people", "Links"), logical(1))))
  expect_identical(projected, before)
  expect_error(SOM_PlotMap3D(projected, show_links = NA), "TRUE or FALSE")
})

test_that("3D projected symbols encode distance fit independently of cluster colours", {
  skip_if_not_installed("plotly")
  model <- Round10Model()
  data <- EmbeddedTestData("Projection")[1:8, ]
  projected <- suppressWarnings(suppressMessages(Cluster_Project(model, data, benchmark_resamples = 5L)))
  projected$DataWithClusters$DistanceFit <- factor(rep(c("Typical", "Unusual", "Outlier"), length.out = 8L), levels = c("Typical", "Unusual", "Outlier"))
  before <- projected
  for (color in c("Cluster", "NoveltyP")) {
    traces <- suppressMessages(plotly::plotly_build(SOM_PlotMap3D(projected, color_by = color)))$x$data
    # Each DistanceFit level is its own clickable legend trace
    levels <- c("Typical", "Unusual", "Outlier")
    fit <- as.character(projected$DataWithClusters$DistanceFit)
    for (i in seq_along(levels)) {
      people <- Filter(function(trace) identical(trace$legendgroup, paste0("fit-", levels[i])), traces)
      expect_length(people, 1L)
      people <- people[[1]]
      expect_match(people$name, paste0("^", levels[i], " \\(n = ", sum(fit == levels[i]), "\\)"))
      expect_true(all(people$marker$symbol == c("circle", "diamond", "x")[i]))
      if (color == "Cluster") {
        nodes <- traces[[2]]
        cluster <- as.integer(sub(".*<br>Cluster: ", "", nodes$text))
        palette <- nodes$marker$color[match(projected$DataWithClusters$Cluster[fit == levels[i]], cluster)]
        expect_identical(as.character(people$marker$color), as.character(palette))
      }
    }
  }
  traces <- suppressMessages(plotly::plotly_build(SOM_PlotMap3D(projected, shape_by = "none")))$x$data
  people <- Filter(function(trace) identical(trace$name, "Projected people"), traces)[[1]]
  expect_true(all(people$marker$symbol == "circle"))
  expect_false(any(vapply(traces, function(trace) identical(trace$legendgroup, "fit-Typical"), logical(1))))
  expect_error(SOM_PlotMap3D(projected, color_by = "DistanceFit"), "arg")
  expect_error(SOM_PlotMap3D(projected, color_by = "FitClass"), "arg")
  expect_identical(projected, before)
})

test_that("FitSummary keeps both answers and Cluster_PlotMembershipNovelty draws them", {
  expect_identical(as.character(.ClusterFitSummary(
    factor(c("Typical", "Outlier", NA, "Unusual")), factor(c("Clear", "Clear", NA, "Uncertain")))),
    c("Clear member, typical distance", "Clear member, very far from map", "Not mapped",
      "Between clusters, far from map"))
  model <- Round10Model(id = TRUE)
  people <- model$DataWithClusters
  expect_true(is.factor(people$FitSummary))
  expect_identical(is.na(people$SOM_Node), people$FitSummary == "Not mapped")
  plot <- Cluster_PlotMembershipNovelty(model)
  expect_s3_class(plot, "ggplot")
  expect_warning(ggplot2::ggplotGrob(plot), NA)
  built <- ggplot2::ggplot_build(plot)$data[[3]]
  expect_equal(nrow(built), sum(is.finite(people$MembershipProbability) & is.finite(people$NoveltyP)))
  expect_setequal(unique(built$shape), c(16, 17)[c(any(!people$Flag_BoundaryParticipant %in% TRUE), any(people$Flag_BoundaryParticipant %in% TRUE))])
  expect_error(Cluster_PlotMembershipNovelty(list(DataWithClusters = data.frame(A = 1))), "MembershipProbability")
})
