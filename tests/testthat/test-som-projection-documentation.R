test_that("ProjectCluster reference documents the SOM projection contract", {
  path <- testthat::test_path("..", "..", "man", "ProjectCluster.Rd")
  skip_if_not(file.exists(path))
  text <- paste(readLines(path, warn = FALSE), collapse = "\n")
  fields <- c(
    "SOM + Mclust novelty", "NoveltyP", "NoveltyQ", "unusual_alpha", "outlier_alpha",
    "cohort_shift", "screen_sensitivity", "NodeProbAssigned",
    "DataWithClusters", "ProjectionFit$summary",
    "ProjectionFit$by_cluster", "ProjectionFit$out_of_support",
    "ShareOfExcess", "Jensen--Shannon",
    "essentially constant"
  )
  for (field in fields) {
    expect_match(text, field, fixed = TRUE, info = field)
  }
})
