Round12Population <- function(n = 600L) {
  SciDataReportR:::.WithClusterSeed(23492L, {
    group <- sample(c(-1, 1), n, replace = TRUE)
    x <- matrix(stats::rnorm(n * 6L), n, 6L)
    x[, 1:3] <- x[, 1:3] + 2 * group
    x[, 4:6] <- .7 * x[, 1:3] + .6 * x[, 4:6]
    df_Numeric <- as.data.frame(x)
    names(df_Numeric) <- paste0("Measure", 1:6)
    df_Category <- as.data.frame(lapply(1:6, function(j) {
      u <- stats::runif(n)
      p1 <- ifelse(group < 0, .6, .15)
      factor(ifelse(u < p1, "low", ifelse(u < p1 + .25, "middle", "high")),
        levels = c("low", "middle", "high"))
    }))
    names(df_Category) <- paste0("Item", 1:6)
    list(numeric = df_Numeric, categorical = df_Category)
  })
}
Round12Args <- function(pipeline, data) {
  args <- list(data = data, variables = names(data), method = "finalize")
  if (pipeline == "HDBSCAN") {
    args$final_minPts <- 5L
    args$final_cluster_selection_epsilon <- 0
  } else args$final_k <- 2L
  if (grepl("MClust", pipeline)) args$final_model <- 6L
  if (pipeline == "LatentClass") args$nrep <- 2L
  if (startsWith(pipeline, "PCA_") || pipeline == "MCA_MClust") args$components <- 3L
  args
}
Round12Pipelines <- c("MClust", "KMeans", "PCA_MClust", "PCA_KMeans", "HDBSCAN",
  "Gower_PAM", "LatentClass", "MCA_MClust", "Hierarchical")


.Round12Models <- new.env(parent = emptyenv())
Round12Model <- function(pipeline) {
  if (is.null(.Round12Models[[pipeline]])) {
    population <- Round12Population()
    data <- population[[if (pipeline %in% c("LatentClass", "MCA_MClust")) "categorical" else "numeric"]]
    .Round12Models[[pipeline]] <- suppressWarnings(suppressMessages(do.call(
      get(paste0("CreateClusterModel_", pipeline)), Round12Args(pipeline, data[1:400, ]))))
  }
  .Round12Models[[pipeline]]
}

test_that("in-sample ranks count conservative ties and respect finite reference resolution", {
  model <- structure(list(vars_used = "A", ModelInfo_KMeans = list(kmeans_model = list(centers = matrix(c(0, 10), 2L))),
    Specification = list(preprocessing = list(Scaling = "None")),
    DataWithClusters = data.frame(A = c(0, 1, 9, 10), Cluster = c(1L, 1L, 2L, 2L))), class = "Pipeline_KMeans")
  people <- data.frame(A = c(0, 1, 5, NA, Inf))
  screen <- SciDataReportR:::.NativeNoveltyScreen(model, people)
  expect_equal(screen$p, c(1, 3 / 5, 1 / 5, NA, NA))
  expect_identical(screen$summary$OutOf, c(3L, 3L))
  expect_identical(screen$summary$N, c(NA_integer_, 0L))
  expect_match(screen$summary$Note[2], "Fewer than 99")
  expect_identical(screen$summary$Value[2], "0.0%")
  combined <- SciDataReportR:::.NativeNoveltyCombine(c(0, 1, 2), 4, c(0, 2, 4), 8)
  expect_equal(combined$reference, c(-2, 0, 2))
  expect_equal(combined$projected, 6)
  constant <- SciDataReportR:::.NativeNoveltyCombine(rep(1, 3), 1, rep(0, 3), 1)
  expect_true(all(is.finite(constant$reference)))
  expect_true(is.finite(constant$projected))
  expect_gt(constant$projected, max(constant$reference))
})

test_that("the one-population simulation records rather than tunes in-sample screen rates", {
  population <- Round12Population()
  rows <- list()
  for (pipeline in Round12Pipelines) {
    model <- Round12Model(pipeline)
    data <- population[[if (pipeline %in% c("LatentClass", "MCA_MClust")) "categorical" else "numeric"]]
    result <- suppressMessages(suppressWarnings(Cluster_Project(model, data[401:600, ])))
    p <- result$DataWithClusters$NoveltyP_InSample
    expect_length(p, 200L)
    expect_true(all(is.finite(p)), info = pipeline)
    shares <- c(mean(p <= .01), mean(p <= .05))
    expect_true(all(is.finite(shares) & shares >= 0 & shares <= 1), info = pipeline)
    rows[[pipeline]] <- data.frame(Pipeline = pipeline, At001 = shares[1], At005 = shares[2])
    expect_false("NoveltyP_InSample" %in% names(model$DataWithClusters))
    expect_true(all(is.finite(result$DataWithClusters$NoveltyP)))
    summary <- result$ProjectionFit$summary
    screen_row <- summary[summary$Metric == "Profiles with NoveltyP (in-sample) \u2264 0.01", ]
    expect_equal(nrow(screen_row), 1L)
    expect_identical(screen_row$N, as.integer(sum(p <= .01)))
    expect_identical(screen_row$OutOf, 200L)
    expect_identical(screen_row$Value, sprintf("%.1f%%", 100 * mean(p <= .01)))
  }
  rates <- do.call(rbind, rows)
  message(paste(c("IN_SAMPLE_RATES", apply(rates, 1, function(row) paste(row, collapse = " | "))), collapse = "\n"))
})

test_that("all nine screens preserve singleton values, missing rows and applicable training ranks", {
  population <- Round12Population()
  for (pipeline in Round12Pipelines) {
    model <- Round12Model(pipeline)
    before <- model
    data <- population[[if (pipeline %in% c("LatentClass", "MCA_MClust")) "categorical" else "numeric"]]
    people <- data[c(1L, 2L, 401L, 402L, 403L), ]
    people[5L, ] <- NA
    result <- suppressMessages(suppressWarnings(Cluster_Project(model, people)))
    p <- result$DataWithClusters$NoveltyP_InSample
    singleton <- suppressMessages(suppressWarnings(Cluster_Project(model, people[1L, , drop = FALSE])))
    expect_identical(singleton$DataWithClusters$NoveltyP_InSample, p[1L], info = pipeline)
    if (pipeline != "HDBSCAN") {
      reference_parts <- SciDataReportR:::.NativeNoveltyReference(model)
      parts <- SciDataReportR:::.NativeNoveltyParts(model, model$DataWithClusters)
      combined <- SciDataReportR:::.NativeNoveltyCombine(reference_parts$main, parts$main,
        reference_parts$reconstruction, parts$reconstruction)
      expected <- SciDataReportR:::.SOMConformalP(combined$projected[1:2], combined$reference)
      expect_identical(p[1:2], expected, info = pipeline)
    }
    expect_true(is.na(p[5L]))
    expect_identical(model, before)
    empty <- Cluster_Project(model, people[integer(), , drop = FALSE])
    expect_length(empty$DataWithClusters$NoveltyP_InSample, 0L)
    row <- empty$ProjectionFit$summary[empty$ProjectionFit$summary$Metric == "Profiles with NoveltyP (in-sample) \u2264 0.01", ]
    expect_identical(row$Value, "unavailable")
    expect_identical(row$OutOf, 0L)
    missing <- suppressMessages(suppressWarnings(Cluster_Project(model, people[5L, , drop = FALSE])))
    expect_true(is.na(missing$DataWithClusters$NoveltyP_InSample))
    no_reference <- model
    no_reference$DataWithClusters <- no_reference$DataWithClusters[integer(), , drop = FALSE]
    screen <- SciDataReportR:::.NativeNoveltyScreen(no_reference, people[1, , drop = FALSE])
    expect_true(is.na(screen$p))
    expect_identical(screen$summary$Value, c("unavailable", "unavailable"))
    expect_match(screen$summary$Note[2], "no finite training reference")
  }
})

test_that("mixture and latent scores are full likelihoods rather than assigned-class distances", {
  model <- Round12Model("MClust")
  x <- SciDataReportR:::.ProjectClusterNumeric(model, model$DataWithClusters[1:3, ])$X
  fit <- model$ModelInfo_MClust$mclust_model
  score <- SciDataReportR:::.NativeNoveltyMixture(x, fit)
  expected <- -mclust::dens(x, fit$modelName, fit$parameters, logarithm = TRUE)
  expect_equal(score, as.numeric(expected), tolerance = 1e-12)
  joint <- vapply(seq_along(fit$parameters$pro), function(k) {
    covariance <- fit$parameters$variance$sigma[, , k]
    log(fit$parameters$pro[k]) - .5 * (ncol(x) * log(2 * pi) +
      as.numeric(determinant(covariance, logarithm = TRUE)$modulus) +
      stats::mahalanobis(x[1L, ], fit$parameters$mean[, k], covariance))
  }, numeric(1))
  largest <- max(joint)
  expect_equal(score[1L], -(largest + log(sum(exp(joint - largest)))))
  model <- Round12Model("LatentClass")
  person <- model$DataWithClusters[1L, ]
  fit <- model$ModelInfo_LatentClass$lca_model
  likelihood <- fit$P
  for (variable in model$vars_used) {
    category <- match(as.character(person[[variable]]), model$Specification$preprocessing$levels[[variable]])
    likelihood <- likelihood * fit$probs[[variable]][, category]
  }
  expect_equal(SciDataReportR:::.NativeNoveltyParts(model, person)$main, -log(sum(likelihood)))
})

test_that("discarded PCA directions contribute and MCA reconstruction can fall back explicitly", {
  model <- Round12Model("PCA_KMeans")
  variables <- model$vars_used
  weights <- as.matrix(model$Specification$preprocessing$PCAObject$pcaresults$weights)[variables, , drop = FALSE]
  direction <- qr.Q(qr(weights), complete = TRUE)[, ncol(weights) + 1L]
  people <- model$DataWithClusters[1L, variables, drop = FALSE]
  shifted <- people
  raw_sd <- vapply(model$DataWithClusters[variables], stats::sd, numeric(1))
  shifted[1L, ] <- as.numeric(shifted[1L, ]) + 10 * direction * raw_sd
  original <- SciDataReportR:::.NativeNoveltyParts(model, people)
  novel <- SciDataReportR:::.NativeNoveltyParts(model, shifted)
  expect_equal(novel$main, original$main, tolerance = 1e-8)
  expect_gt(novel$reconstruction, original$reconstruction)
  expect_lte(SciDataReportR:::.NativeNoveltyScreen(model, shifted)$p, .01)
  model <- Round12Model("MClust")
  extreme <- model$DataWithClusters[1L, model$vars_used, drop = FALSE]
  extreme[] <- 1000
  expect_equal(SciDataReportR:::.NativeNoveltyScreen(model, extreme)$p, 1 / 401)
  model <- Round12Model("MCA_MClust")
  model$Specification$preprocessing$MCAObject$mcaresults$call$marge.col <- NULL
  result <- SciDataReportR:::.NativeNoveltyScreen(model, model$DataWithClusters[1:2, ])
  expect_true(all(is.finite(result$p)))
  expect_match(result$summary$Note[2], "MCA reconstruction unavailable; main score alone")
})

test_that("all-noise HDBSCAN cannot calibrate but its informational screen remains unavailable", {
  df_People <- data.frame(A = sin(1:20), B = cos(1:20))
  expect_error(suppressWarnings(suppressMessages(CreateClusterModel_HDBSCAN(df_People, names(df_People),
    method = "finalize", final_minPts = 20L, final_cluster_selection_epsilon = 0))), "unavailable novelty scores")
  model <- suppressWarnings(suppressMessages(SciDataReportR:::.WithoutNativeCalibration(
    CreateClusterModel_HDBSCAN(df_People, names(df_People), method = "finalize",
      final_minPts = 20L, final_cluster_selection_epsilon = 0))))
  screen <- SciDataReportR:::.NativeNoveltyScreen(model, df_People[1, , drop = FALSE])
  expect_true(is.na(screen$p))
  expect_identical(tail(screen$summary$Value, 1L), "unavailable")
  expect_match(tail(screen$summary$Note, 1L), "No training cores")
})


test_that("HDBSCAN training references omit self and retain genuine duplicate matches", {
  model <- Round12Model("HDBSCAN")
  info <- model$ModelInfo_HDBSCAN
  core_rows <- which(info$core_clusters > 0L)
  reference <- SciDataReportR:::.NativeNoveltyReference(model)
  expect_gt(length(core_rows), 1L)
  expect_false(anyDuplicated(as.data.frame(info$core_points)) > 0L)
  expect_true(all(is.finite(reference$main[core_rows])))
  expect_true(all(reference$main[core_rows] > 0))
  first <- core_rows[1L]
  other <- core_rows[core_rows != first]
  expected <- min(sqrt(rowSums(sweep(info$core_points[other, , drop = FALSE], 2L, info$core_points[first, ], "-")^2)))
  expect_equal(reference$main[first], expected)
  projected <- SciDataReportR:::.NativeNoveltyParts(model, model$DataWithClusters[first, , drop = FALSE])
  expect_identical(projected$main, 0)
  expect_match(reference$note, "leaves out")
  model <- structure(list(vars_used = c("A", "B"),
    ModelInfo_HDBSCAN = list(core_points = cbind(c(0, 0, 2), c(0, 0, 0)), core_clusters = rep(1L, 3)),
    DataWithClusters = data.frame(A = c(0, 0, 2), B = 0, Cluster = 1L),
    Specification = list(preprocessing = list(Scaling = "None"))), class = "Pipeline_HDBSCAN")
  expect_equal(SciDataReportR:::.NativeNoveltyReference(model)$main, c(0, 0, 2))
  model$ModelInfo_HDBSCAN$core_clusters <- c(1L, 0L, 0L)
  reference <- SciDataReportR:::.NativeNoveltyReference(model)
  expect_true(is.na(reference$main[1L]))
  expect_equal(reference$main[2:3], c(0, 2))
  model$ModelInfo_HDBSCAN$core_clusters[] <- 0L
  expect_true(all(is.na(SciDataReportR:::.NativeNoveltyReference(model)$main)))
})

test_that("medoid references omit actual prototypes even when their share is large", {
  for (pipeline in c("Hierarchical", "Gower_PAM")) {
    df_People <- data.frame(A = c(0, .1, .3, 10, 10.2, 10.3), B = c(0, .2, .1, 10, 10.1, 10.3))
    model <- suppressWarnings(suppressMessages(do.call(get(paste0("CreateClusterModel_", pipeline)),
      list(data = df_People, variables = names(df_People), method = "finalize", final_k = 2L))))
    info <- model[[SciDataReportR:::.ClusterNativeInfo(model)]]
    indices <- if (pipeline == "Hierarchical") match(info$medoid_row_ids, model$DataWithClusters$.row_id) else info$pam_model$id.med
    reference <- SciDataReportR:::.NativeNoveltyReference(model)
    original <- SciDataReportR:::.NativeNoveltyParts(model, model$DataWithClusters)
    expect_equal(length(indices), 2L)
    expect_true(all(is.na(reference$main[indices])))
    expect_identical(reference$main[-indices], original$main[-indices])
    expect_match(reference$note, "excludes 2 actual medoid rows of 6")
    projected <- Cluster_Project(model, df_People[indices, , drop = FALSE])
    expect_true(all(projected$DataWithClusters$NoveltyP_InSample == 1))
    expect_match(tail(projected$ProjectionFit$summary$Note, 1L), "excludes 2 actual medoid")
  }
  # Exclude by identity/index, not by zero distance: duplicate people remain.
  model <- structure(list(vars_used = "A", DataWithClusters = data.frame(A = c(0, 0, 1, 10, 10, 11),
    Cluster = c(1L, 1L, 1L, 2L, 2L, 2L), .row_id = 1:6),
    ModelInfo_Hierarchical = list(medoids = matrix(c(0, 10), 2L), medoid_row_ids = c(1L, 4L), distance = "euclidean"),
    Specification = list(preprocessing = list(Scaling = "None"))), class = "Pipeline_Hierarchical")
  reference <- SciDataReportR:::.NativeNoveltyReference(model)
  expect_true(all(is.na(reference$main[c(1, 4)])))
  expect_identical(reference$main[c(2, 5)], c(0, 0))
})

test_that("singleton centroids are excluded without changing ordinary centroid references", {
  model <- structure(list(vars_used = "A", DataWithClusters = data.frame(A = c(0, 10, 11), Cluster = c(1L, 2L, 2L)),
    ModelInfo_KMeans = list(kmeans_model = list(centers = matrix(c(0, 10.5), 2L))),
    Specification = list(preprocessing = list(Scaling = "None"))), class = "Pipeline_KMeans")
  reference <- SciDataReportR:::.NativeNoveltyReference(model)
  expect_true(is.na(reference$main[1L]))
  expect_identical(reference$main[2:3], c(.5, .5))
  expect_match(reference$note, "singleton centroid")
})


test_that("medoid identities survive missing rows, duplicate profiles and nonnumeric IDs", {
  df_People <- data.frame(A = c(NA, 0, 0, 1, 10, 10, 11), B = c(NA, 0, 0, 1, 10, 10, 11),
    .row_id = letters[1:7])
  for (pipeline in c("Hierarchical", "Gower_PAM")) {
    model <- suppressWarnings(suppressMessages(do.call(get(paste0("CreateClusterModel_", pipeline)),
      list(data = df_People, variables = c("A", "B"), method = "finalize", final_k = 2L))))
    reference <- SciDataReportR:::.NativeNoveltyReference(model)
    expect_true(is.na(reference$main[1L]))
    expect_identical(sum(is.finite(reference$main)), 4L)
    expect_identical(sum(reference$main == 0, na.rm = TRUE), 2L)
  }
})
