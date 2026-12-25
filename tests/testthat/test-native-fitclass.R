UncertainFixture <- function() {
  set.seed(7241L)
  MakePeople <- function(n) {
    group <- rep(c(-1, 1), length.out = n)
    df_People <- as.data.frame(matrix(stats::rnorm(n * 4L), n, 4L) + .65 * group)
    names(df_People) <- paste0("Measure", 1:4)
    df_People
  }
  training <- MakePeople(120L)
  projection <- MakePeople(48L)
  Categorical <- function(data) as.data.frame(lapply(data, function(x)
    factor(cut(x, breaks = c(-Inf, -.5, .5, Inf), labels = c("low", "middle", "high")))))
  list(numeric = list(training = training, projection = projection),
    categorical = list(training = Categorical(training), projection = Categorical(projection)))
}
UncertainArgs <- function(pipeline, input) {
  args <- list(data = input$training, variables = names(input$training),
    method = "finalize", final_k = if (pipeline == "PCA_MClust") 3L else 2L)
  if (pipeline != "LatentClass") args$final_model <- switch(pipeline, MClust = 6L, MCA_MClust = 1L, 2L)
  if (pipeline == "LatentClass") args$nrep <- 2L
  args
}


.NativeUncertainModels <- new.env(parent = emptyenv())
NativeUncertainModel <- function(pipeline) {
  if (is.null(.NativeUncertainModels[[pipeline]])) {
    fixtures <- UncertainFixture()
    input <- fixtures[[if (pipeline %in% c("MClust", "PCA_MClust")) "numeric" else "categorical"]]
    .NativeUncertainModels[[pipeline]] <- suppressWarnings(suppressMessages(
      do.call(get(paste0("CreateClusterModel_", pipeline)), UncertainArgs(pipeline, input))))
  }
  .NativeUncertainModels[[pipeline]]
}

test_that("all FitClass paths retain one complete level vector and reject invalid labels", {
  expected <- c("Good fit", "Uncertain membership", "Unusual profile", "Outlier",
    "Member of candidate new group", "Not mapped (incomplete data)")
  expect_identical(SciDataReportR:::.SOMFitClassLevels, expected)
  for (boundary in list(NULL, FALSE, TRUE)) {
    result <- SciDataReportR:::.SOMFitClass(c(TRUE, FALSE), c(FALSE, NA), boundary = boundary)
    expect_identical(levels(result), expected)
    expect_false(anyNA(result))
  }
  expect_identical(levels(SciDataReportR:::.ClusterFitClass(character())), expected)
  expect_error(SciDataReportR:::.ClusterFitClass(c("Good fit", NA)), "Internal FitClass error.*<NA>")
  expect_error(SciDataReportR:::.ClusterFitClass("unknown"), "Internal FitClass error.*unknown")
  expect_identical(as.character(SciDataReportR:::.ClusterFitClass(expected)), expected)
})

test_that("overlapping native groups use boundary membership and cross-fitted distance precedence", {
  fixtures <- UncertainFixture()
  for (pipeline in c("MClust", "PCA_MClust", "MCA_MClust", "LatentClass")) {
    input <- fixtures[[if (pipeline %in% c("MClust", "PCA_MClust")) "numeric" else "categorical"]]
    model <- NativeUncertainModel(pipeline)
    projected <- suppressWarnings(suppressMessages(Cluster_Project(model, input$projection)))
    for (object in list(model, projected)) {
      people <- object$DataWithClusters
      expect_false(anyNA(people$FitClass))
      expect_identical(people$Membership == "Uncertain", people$Flag_BoundaryParticipant)
      expect_identical(people$FitClass == "Uncertain membership",
        people$DistanceFit == "Typical" & people$Flag_BoundaryParticipant)
      expect_false(any(people$Flag_NewGroupMember))
    }
    summary <- projected$ProjectionFit$summary
    row <- summary[summary$Metric == "Membership: Uncertain", ]
    expect_equal(row$N, sum(projected$DataWithClusters$Flag_BoundaryParticipant))
    expect_false(any(summary$Metric %in% c("Boundary", "FitClass: Uncertain membership", "FitClass: Outlier", "FitClass: Unusual profile")))
  }
})

test_that("unmapped native people have an explicit class alongside uncertain people", {
  for (pipeline in c("MClust", "PCA_MClust", "MCA_MClust", "LatentClass")) {
    model <- NativeUncertainModel(pipeline)
    fixtures <- UncertainFixture()
    input <- fixtures[[if (pipeline %in% c("MClust", "PCA_MClust")) "numeric" else "categorical"]]
    input$projection[nrow(input$projection), ] <- NA
    projected <- suppressWarnings(suppressMessages(Cluster_Project(model, input$projection)))
    expect_false(anyNA(projected$DataWithClusters$FitClass))
    expect_identical(as.character(tail(projected$DataWithClusters$FitClass, 1L)), "Not mapped (incomplete data)")
  }
})
