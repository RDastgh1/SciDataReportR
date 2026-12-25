test_that("Cluster_Project reference documents the SOM projection contract", {
  paths <- testthat::test_path("..", "..", "man",
    c("Cluster_Project.Rd", "cluster-projection-diagnostics.Rd"))
  skip_if_not(dir.exists(dirname(paths[1])))
  expect_true(all(file.exists(paths)))
  pages <- lapply(paths, readLines, warn = FALSE)
  expect_true(any(grepl("link{cluster-projection-diagnostics}", pages[[1]], fixed = TRUE)))
  text <- paste(unlist(pages), collapse = "\n")
  fields <- c(
    "SOM + Mclust novelty", "NoveltyP", "NoveltyQ", "unusual_alpha", "outlier_alpha",
    "cohort_shift", "screen_sensitivity", "NodeProbAssigned",
    "DataWithClusters", "ProjectionFit$summary",
    "ProjectionFit$by_cluster", "ProjectionFit$out_of_support",
    "ShareOfExcess", "Jensen--Shannon",
    "essentially constant", "ProjectionFit$groups$verdict"
  )
  for (field in fields) {
    expect_match(text, field, fixed = TRUE, info = field)
  }
})
