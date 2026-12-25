Round11Inputs <- function(categorical = FALSE) {
  i <- seq_len(60L)
  df_Numeric <- data.frame(A = sin(i) + ifelse(i <= 30, -4, 4),
    B = cos(i * .7) + ifelse(i <= 30, -3, 3),
    C = sin(i * 1.7) + ifelse(i <= 30, -2, 2))
  df_Category <- as.data.frame(lapply(seq_len(4L), function(j)
    factor(ifelse((i + j) %% 13L == 0L, i > 30L, i <= 30L), levels = c(FALSE, TRUE))))
  names(df_Category) <- paste0('Item', 1:4)
  training <- if (categorical) df_Category else df_Numeric
  projection <- training[c(1, 17, 32, 48, 4, 8), ]
  if (!categorical) projection[5, ] <- c(40, -40, 40)
  projection[6, ] <- NA
  list(training = training, projection = projection)
}
Round11Args <- function(pipeline, mode = 'finalize') {
  inputs <- Round11Inputs(pipeline %in% c('LatentClass', 'MCA_MClust', 'Gower_PAM'))
  args <- list(data = inputs$training, variables = names(inputs$training), method = mode)
  if (pipeline == 'HDBSCAN') {
    args[[if (mode == 'finalize') 'final_minPts' else 'minPts_range']] <- 3L
    args[[if (mode == 'finalize') 'final_cluster_selection_epsilon' else 'cluster_selection_epsilon_range']] <- 0
  } else {
    args[[if (mode == 'finalize') 'final_k' else 'k_range']] <- 2L
    if (grepl('MClust', pipeline)) args[[if (mode == 'finalize') 'final_model' else 'models']] <- 1L
  }
  if (pipeline == 'LatentClass') args$nrep <- 2L
  if (pipeline == 'MCA_MClust') args$mca_variance_threshold <- 100
  args
}


Round11Pipelines <- c("MClust", "KMeans", "PCA_MClust", "PCA_KMeans", "HDBSCAN",
  "Gower_PAM", "LatentClass", "MCA_MClust", "Hierarchical")
.Round11Models <- new.env(parent = emptyenv())
Round11Model <- function(pipeline) {
  if (is.null(.Round11Models[[pipeline]])) .Round11Models[[pipeline]] <-
    suppressWarnings(suppressMessages(do.call(get(paste0("CreateClusterModel_", pipeline)), Round11Args(pipeline))))
  .Round11Models[[pipeline]]
}

test_that("native assignments retain their pinned values with calibrated fit decisions", {
  for (pipeline in Round11Pipelines) {
    model <- Round11Model(pipeline)
    inputs <- Round11Inputs(pipeline %in% c("LatentClass", "MCA_MClust", "Gower_PAM"))
    projection <- suppressWarnings(suppressMessages(Cluster_Project(model, inputs$projection)))
    # dbscan versions can number the same two groups in either order.
    # Verify the full partition and require the projection to reuse its labels.
    labels <- if (pipeline == "HDBSCAN") {
      unique(model$DataWithClusters$Cluster)
    } else if (pipeline == "LatentClass") c(2L, 1L) else c(1L, 2L)
    expect_identical(sort(labels), 1:2, info = pipeline)
    expect_identical(model$DataWithClusters$Cluster, rep(labels, each = 30L), info = pipeline)
    expected <- c(rep(labels, each = 2L), 2L, NA_integer_)
    if (pipeline == "HDBSCAN") expected[5] <- 0L
    if (pipeline %in% c("Gower_PAM", "MCA_MClust")) expected[5] <- 1L
    expect_identical(projection$DataWithClusters$Cluster, expected, info = pipeline)
    people <- projection$DataWithClusters
    expect_false(anyNA(people$FitClass), info = pipeline)
    expect_identical(people$FitClass == "Outlier", (people$DistanceFit == "Outlier") %in% TRUE, info = pipeline)
    for (people in list(model$DataWithClusters, projection$DataWithClusters)) {
      expect_true(all(c("DistanceFit", "Membership") %in% names(people)), info = pipeline)
      expect_identical(as.character(people$DistanceFit[people$Flag_Outlier %in% TRUE]),
        rep("Outlier", sum(people$Flag_Outlier %in% TRUE)), info = pipeline)
      expect_true("NoveltyP" %in% names(people), info = pipeline)
    }
    expect_identical(levels(projection$DataWithClusters$FitClass),
      SciDataReportR:::.SOMFitClassLevels)
    for (object in list(model, projection)) {
      people <- object$DataWithClusters
      expect_type(people$Cluster, "integer")
      expect_false(any(c("PosteriorMax", "Uncertainty", "Projection_Fit_Class") %in% names(people)))
      expect_false(any(grepl("^prob_[0-9]+$", names(people))))
      expect_false("ModelInfo" %in% names(object))
      info <- object[[SciDataReportR:::.ClusterNativeInfo(model)]]
      expect_null(info$plots)
      expect_null(info$FitDiagnostics$plots)
      probability <- pipeline %in% c("MClust", "PCA_MClust", "MCA_MClust", "LatentClass")
      columns <- c("MembershipProbability", "Entropy", "Margin", "Flag_BoundaryParticipant", "BoundaryReason")
      expect_identical(all(columns %in% names(people)), probability)
      if (probability) {
        probabilities <- as.matrix(people[, grep("^Prob_", names(people)), drop = FALSE])
        mapped <- !is.na(people$Cluster)
        expect_equal(rowSums(probabilities[mapped, , drop = FALSE]), rep(1, sum(mapped)), ignore_attr = TRUE)
        expect_equal(people$MembershipProbability[mapped], apply(probabilities[mapped, , drop = FALSE], 1, max), ignore_attr = TRUE)
        expect_identical(people$Flag_BoundaryParticipant[mapped],
          people$Margin[mapped] < .2 | people$Entropy[mapped] > .6)
      }
    }
    expect_s3_class(ggplot2::ggplotGrob(projection$ProjectionFit$plots$projection_fit_class_bar), "gtable")
  }
})

test_that("all native selected specifications round-trip directly through finalize", {
  for (pipeline in Round11Pipelines) {
    fn <- get(paste0("CreateClusterModel_", pipeline))
    args <- Round11Args(pipeline, "exploratory")
    review <- suppressWarnings(suppressMessages(do.call(fn, args)))
    selected <- review$Specification$selected
    expect_true(length(selected) > 0, info = pipeline)
    args <- args[setdiff(names(args), c("k_range", "models", "minPts_range", "cluster_selection_epsilon_range", "method"))]
    final <- suppressWarnings(suppressMessages(do.call(fn, c(args, list(method = "finalize"), selected))))
    expect_identical(final$DataWithClusters$Cluster, review$DataWithClusters$Cluster, info = pipeline)
    expect_equal(final$Specification$selected, selected, info = pipeline)
    expect_s3_class(Cluster_PlotFitReview(final), "ggplot")
    if (startsWith(pipeline, "PCA_")) expect_true("ModelInfo_PCA" %in% names(final))
    if (pipeline == "MCA_MClust") expect_true("ModelInfo_MCA" %in% names(final))
  }
})

test_that("native snapshots handle one person and no mappable people", {
  for (pipeline in Round11Pipelines) {
    model <- Round11Model(pipeline)
    inputs <- Round11Inputs(pipeline %in% c("LatentClass", "MCA_MClust", "Gower_PAM"))
    for (rows in list(1L, 6L, c(6L, 6L))) {
      projection <- suppressWarnings(suppressMessages(Cluster_Project(model, inputs$projection[rows, , drop = FALSE])))
      summary <- projection$ProjectionFit$summary
      expect_named(summary, c("Metric", "Value", "N", "OutOf", "Note"))
      expect_type(summary$N, "integer")
      expect_type(summary$OutOf, "integer")
      expect_identical(summary$N[summary$Metric == "People projected"], length(rows))
      expect_identical(summary$N[summary$Metric == "Mapped"], if (rows[1] == 1L) 1L else 0L)
      expect_false(any(c("Outliers", "Unusual profiles", "Beyond training", "Candidate new groups") %in% summary$Metric))
      expect_true(all(c("Median NoveltyP", "Median distance percentile") %in% summary$Metric))
      expect_true(all(c("Median NoveltyP (in-sample)",
        "Profiles with NoveltyP (in-sample) \u2264 0.01") %in% summary$Metric))
      expect_equal(nrow(projection$DataWithClusters), length(rows))
      if (rows[1] == 6L) expect_true(all(projection$DataWithClusters$FitClass == "Not mapped (incomplete data)"))
    }
  }
})

test_that("native boundaries decide membership without changing distance fit", {
  model <- Round11Model("MClust")
  args <- Round11Args("MClust")
  args$boundary_margin_threshold <- 1
  args$boundary_entropy_threshold <- 0
  alternative <- suppressWarnings(suppressMessages(do.call(CreateClusterModel_MClust, args)))
  inputs <- Round11Inputs()
  first <- suppressWarnings(suppressMessages(Cluster_Project(model, inputs$projection)))
  second <- suppressWarnings(suppressMessages(Cluster_Project(alternative, inputs$projection)))
  expect_identical(first$DataWithClusters$Cluster, second$DataWithClusters$Cluster)
  expect_identical(first$DataWithClusters$DistanceFit, second$DataWithClusters$DistanceFit)
  expect_true(all(second$DataWithClusters$Membership[!is.na(second$DataWithClusters$Cluster)] == "Uncertain"))
  expect_false(identical(first$DataWithClusters$FitClass, second$DataWithClusters$FitClass))
  expect_identical(first$DataWithClusters$Flag_Outlier, second$DataWithClusters$Flag_Outlier)
  people <- data.frame(Cluster = c(1L, 1L, NA_integer_), MembershipProbability = c(.55, .95, NA),
    Prob_1 = c(.55, .95, NA), Prob_2 = c(.45, .05, NA), MahalanobisDistance = c(10, 10, NA),
    Projection_Fit_Class = c("Potential novel phenotype", "Poor fit to training structure", NA))
  result <- SciDataReportR:::.ClusterNativePeople(people,
    list(boundary_margin_threshold = .2, boundary_entropy_threshold = .6),
    "MahalanobisDistance", list(high_distance_cutoff = 3), probabilistic = TRUE)
  expect_false(any(result$Flag_NewGroupMember, na.rm = TRUE))
  expect_false(any(result$Flag_Outlier, na.rm = TRUE))
  expect_error(CreateClusterModel_MClust(inputs$training, names(inputs$training),
    boundary_margin_threshold = Inf), "Boundary thresholds")
  expect_error(CreateClusterModel_KMeans(inputs$training, names(inputs$training), k = 2L), "finalize setting")
  expect_error(CreateClusterModel_KMeans(inputs$training, names(inputs$training), method = "finalize", k = 2L, final_k = 2L), "only one")
})


test_that("native training preserves incomplete input rows and one-component MCA projects", {
  for (pipeline in Round11Pipelines) {
    args <- Round11Args(pipeline)
    args$data <- rbind(args$data, args$data[1L, , drop = FALSE])
    args$data[nrow(args$data), ] <- NA
    if (pipeline == "MCA_MClust") {
      expect_error(suppressWarnings(suppressMessages(do.call(get(paste0("CreateClusterModel_", pipeline)), args))), "cross-fit|novelty scores")
      next
    }
    model <- suppressWarnings(suppressMessages(do.call(get(paste0("CreateClusterModel_", pipeline)), args)))
    expect_equal(nrow(model$DataWithClusters), 61L)
    if (pipeline == "MCA_MClust") {
      # Pinned before this cleanup: native MCA treats missing categories as information.
      expect_identical(tail(model$DataWithClusters$Cluster, 1), 1L)
      expect_false(tail(model$DataWithClusters$FitClass, 1) == "Not mapped (incomplete data)")
    } else {
      expect_true(is.na(tail(model$DataWithClusters$Cluster, 1)))
      expect_identical(as.character(tail(model$DataWithClusters$FitClass, 1)), "Not mapped (incomplete data)")
    }
  }
  args <- Round11Args("MCA_MClust")
  args$mca_variance_threshold <- 75
  model <- suppressWarnings(suppressMessages(do.call(CreateClusterModel_MCA_MClust, args)))
  expect_length(model$Specification$preprocessing$MCAVariables, 1L)
  projection <- suppressWarnings(suppressMessages(Cluster_Project(model, Round11Inputs(TRUE)$projection[1L, , drop = FALSE])))
  expect_identical(projection$DataWithClusters$Cluster, model$DataWithClusters$Cluster[1L])
})


test_that("native empty cohorts return typed snapshots without fitting", {
  for (pipeline in Round11Pipelines) {
    model <- Round11Model(pipeline)
    inputs <- Round11Inputs(pipeline %in% c("LatentClass", "MCA_MClust", "Gower_PAM"))
    result <- Cluster_Project(model, inputs$projection[integer(), , drop = FALSE])
    expect_equal(nrow(result$DataWithClusters), 0L)
    expect_identical(result$ProjectionFit$summary$N[result$ProjectionFit$summary$Metric == "People projected"], 0L)
    expect_type(result$DataWithClusters$Cluster, "integer")
  }
})

test_that("native annotation never invents outliers without calibration", {
  people <- data.frame(Cluster = c(0L, 1L, NA_integer_), NearestCoreDistance = c(NA, 1, NA))
  result <- SciDataReportR:::.ClusterNativePeople(people, list(), "NearestCoreDistance", list())
  expect_identical(result$Cluster, people$Cluster)
  expect_false(anyNA(result$FitClass))
  expect_true(all(is.na(result$NoveltyP)))
  expect_false(any(result$Flag_Outlier, na.rm = TRUE))
  expect_error(SciDataReportR:::.ClusterFitClass("invalid"), "Internal FitClass error")
})

test_that("only redundant native uncertainty is removed", {
  people <- data.frame(Cluster = 1L, MembershipProbability = .8, Prob_1 = .8,
    Prob_2 = .2, Uncertainty = .3, MahalanobisDistance = 1,
    Projection_Fit_Class = "Good fit")
  annotate <- function(people) SciDataReportR:::.ClusterNativePeople(people,
    list(boundary_margin_threshold = .2, boundary_entropy_threshold = .6),
    "MahalanobisDistance", list(high_distance_cutoff = 3), probabilistic = TRUE)
  result <- annotate(people)
  expect_identical(result$ClassificationUncertainty, .3)
  expect_false("Uncertainty" %in% names(result))
  people$Uncertainty <- 1 - people$MembershipProbability
  expect_false("ClassificationUncertainty" %in% names(annotate(people)))
  people <- data.frame(Cluster = 1L, Uncertainty = .3, DistanceToCentroid = 1,
    Projection_Fit_Class = "Good fit")
  result <- SciDataReportR:::.ClusterNativePeople(people, list(), "DistanceToCentroid",
    list(high_distance_cutoff = 3), input_columns = "Uncertainty")
  expect_identical(result$Uncertainty, .3)
})
