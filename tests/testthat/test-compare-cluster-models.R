ComparisonFixture <- function(projection = FALSE, id = FALSE) {
  people <- data.frame(ID = letters[1:5], A = c(1, 2, 3, 4, NA),
    Cluster = c(1L, 1L, 2L, 2L, NA_integer_))
  structure(list(DataWithClusters = people, vars_used = "A", id_var = if (id) "ID" else NULL),
    class = c(if (projection) "Project_KMeans" else "Pipeline_KMeans", "list"))
}

test_that("comparison matches fitted people by IDs or explicitly reported row alignment", {
  model <- ComparisonFixture()
  result <- Cluster_CompareModels(First = model, Second = model)
  expect_identical(result$fitted$Model, c("First", "Second"))
  expect_false("ARI" %in% names(result$fitted))
  expect_equal(nrow(result$projected), 0L)
  expect_identical(result$fitted$N, c(5L, 5L))
  expect_identical(result$fitted$Clusters, rep("2 / 2", 2))
  compared <- Cluster_CompareModels(First = model, Second = model, reference = model)
  expect_equal(compared$fitted$ARI, c(1, 1))
  expect_match(paste(attr(compared, "notes"), collapse = " "), "4 jointly assigned people compared, 1 excluded")
  reordered <- model
  reordered$DataWithClusters <- reordered$DataWithClusters[c(3, 4, 1, 2, 5), ]
  expect_true(is.finite(Cluster_CompareModels(Changed = reordered, reference = model)$fitted$ARI))
  model$id_var <- reordered$id_var <- "ID"
  expect_equal(Cluster_CompareModels(Reordered = reordered, reference = model)$fitted$ARI, 1)
  reordered$DataWithClusters$ID[2] <- reordered$DataWithClusters$ID[1]
  expect_match(paste(attr(Cluster_CompareModels(Duplicated = reordered, reference = model), "notes"), collapse = " "), "duplicated")
  reordered$DataWithClusters$ID <- LETTERS[1:5]
  expect_match(paste(attr(Cluster_CompareModels(Different = reordered, reference = model), "notes"), collapse = " "), "identifier sets differ")
  different <- ComparisonFixture()
  different$vars_used <- "Unshared"
  expect_equal(Cluster_CompareModels(Different = different, reference = ComparisonFixture(), match = "row")$fitted$ARI, 1)
  single <- ComparisonFixture()
  single$DataWithClusters$Cluster[-1] <- NA_integer_
  expect_match(paste(attr(Cluster_CompareModels(Single = single, reference = ComparisonFixture()), "notes"), collapse = " "), "fewer than two")
  noise <- ComparisonFixture()
  noise$DataWithClusters$Cluster[1:4] <- 0L
  result <- Cluster_CompareModels(Noise = noise, reference = noise)
  expect_equal(result$fitted$ARI, 1)
  expect_identical(result$fitted$Clusters, "4")
  expect_match(paste(attr(result, "notes"), collapse = " "), "noise 0 first")
  expect_error(Cluster_CompareModels(model), "uniquely named")
  expect_error(Cluster_CompareModels(A = model, A = model), "uniquely named")
  expect_error(Cluster_CompareModels(A = list()), "fitted clustering")
  expect_error(Cluster_CompareModels(A = model, reference = ComparisonFixture(TRUE)), "reference must be a fitted")
})

test_that("projection comparison counts components and reports positive labelled drift only", {
  model <- ComparisonFixture(TRUE)
  model$DataWithClusters$DistanceFit <- c("Typical", "Unusual", "Outlier", "Typical", NA)
  model$DataWithClusters$Membership <- c("Clear", "Uncertain", "Clear", "Not assessed", NA)
  model$ProjectionFit <- list(variable_drift = data.frame(Variable = c("A", "B"),
    Label = c("Measurement A", "Measurement B"), ShareOfExcess = c(.2, .8), ExcessSqResidual = c(1, 4)))
  before <- model
  result <- Cluster_CompareModels(Projected = model, reference = ComparisonFixture())
  expect_named(result, c("fitted", "projected"))
  expect_equal(nrow(result$fitted), 0L)
  expect_false("ARI" %in% names(result$projected))
  expect_identical(unlist(result$projected[c("Typical", "Unusual", "Outlier")], use.names = FALSE), c(2L, 1L, 1L))
  expect_identical(unlist(result$projected[c("Clear", "Uncertain", "NotAssessed")], use.names = FALSE), c(2L, 1L, 1L))
  expect_identical(result$projected$TopDriftVariable, "Measurement B")
  expect_true(all(vapply(result$projected[c("N", "Typical", "Unusual", "Outlier", "Clear", "Uncertain", "NotAssessed")], is.integer, logical(1))))
  expect_identical(model, before)
  model$ProjectionFit$variable_drift$ExcessSqResidual <- c(0, 0)
  expect_false("TopDriftVariable" %in% names(Cluster_CompareModels(Projected = model)$projected))
  model$DataWithClusters$DistanceFit <- NULL
  expect_false("Typical" %in% names(Cluster_CompareModels(Legacy = model)$projected))
  model$DataWithClusters <- model$DataWithClusters[FALSE, ]
  expect_identical(Cluster_CompareModels(Empty = model)$projected$N, 0L)
  expect_false("Clusters" %in% names(Cluster_CompareModels(Empty = model)$projected))
})

test_that("embedded SOM k-means, k-means and a projection compare without model lists", {
  df_Training <- EmbeddedTestData()[1:120, ]
  som <- suppressWarnings(suppressMessages(CreateClusterModel_SOM_KMeans(df_Training, names(df_Training),
    method = "finalize", final_k = 2L, som_xdim = 4L, som_ydim = 4L, som_epochs = 5L, Relabel = FALSE)))
  kmeans <- suppressWarnings(suppressMessages(CreateClusterModel_KMeans(df_Training, names(df_Training),
    method = "finalize", final_k = 2L)))
  projected <- suppressWarnings(suppressMessages(Cluster_Project(som, EmbeddedTestData("Projection")[1:8, ], benchmark_resamples = 5L)))
  before <- list(som, kmeans, projected)
  compared <- Cluster_CompareModels(`SOM + k-means` = som, `k-means` = kmeans,
    Projection = projected, reference = som)
  expect_s3_class(compared, "ClusterModelComparison")
  expect_equal(nrow(compared$fitted), 2L)
  expect_equal(nrow(compared$projected), 1L)
  expect_output(print(compared), "Fitted models")
  expect_equal(compared$fitted$ARI[1], 1)
  expect_true(is.finite(compared$fitted$ARI[2]))
  expect_false("ARI" %in% names(compared$projected))
  expect_identical(c(compared$fitted$N, compared$projected$N), c(120L, 120L, 8L))
  expect_equal(compared$projected$NotAssessed, 8L)
  expect_equal(sum(as.integer(strsplit(compared$projected$Clusters, " / ")[[1]])), 8L)
  expect_identical(list(som, kmeans, projected), before)
})

test_that("default matching is footnoted once for aligned different variable sets", {
  model <- ComparisonFixture()
  model$DataWithClusters <- model$DataWithClusters[1:4, ]
  categorical <- model
  categorical$vars_used <- "Item"
  categorical$DataWithClusters$Item <- factor(c("a", "b", "a", "b"))
  categorical$DataWithClusters$A <- NULL
  comparison <- Cluster_CompareModels(Numeric = model, Categorical = categorical, reference = model)
  expect_identical(comparison$fitted$ARI, c(1, 1))
  expect_length(attr(comparison, "notes"), 1L)
  expect_match(attr(comparison, "notes"), "row order assumed")
})

test_that("comparison printing leaves caveats in the notes attribute", {
  model <- ComparisonFixture()
  comparison <- Cluster_CompareModels(Model = model, reference = model)
  expect_true(length(attr(comparison, "notes")) > 0L)
  printed <- capture.output(print(comparison))
  expect_false(any(grepl("Notes:|ARI matching:", printed)))
  expect_true(any(grepl("Fitted models", printed)))
})
