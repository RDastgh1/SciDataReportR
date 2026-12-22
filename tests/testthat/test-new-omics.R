test_that("shared glog, overlap and visualization preserve feature and sample order", {
  df_test <- data.frame(ID = c("a","b","c","d"), Visit = seq_len(4),
                        x = c(-2,0,2,4), y = c(2,4,1,7), Group = c("a","b","a","b"))
  tr <- TransformFeatureMatrix(df_test, "x", method = "glog", glog_lambda = 2)
  expect_equal(tr$data$x, log2((df_test$x + sqrt(df_test$x^2 + 4)) / 2))
  expect_identical(tr$data$ID, df_test$ID)
  df_sets <- data.frame(Set = c("a","a","a","b","b","b","c"), ID = c("x","x","y","y","z",NA,"q"))
  for (method in c("jaccard", "count", "overlap")) {
    edges <- CalculatePathwayOverlap(df_sets, "Set", "ID", method)
    expect_equal(edges$Weight, switch(method, jaccard = 1/3, count = 1, overlap = 0.5))
    expect_equal(edges$Members[[1]], "y")
  }
  expect_equal(nrow(CalculatePathwayOverlap(df_sets,"Set","ID",min_shared_members = 2)),0)
  df_path <- data.frame(Pathway = c("A","B"), NES = c(1,-2), FDR = c(0.03,0.1), Outcome = c("a","a"))
  for (type in c("bubble","matrix","barplot","volcano")) {
    p <- PlotPathwayEnrichment(df_path,"Pathway","NES",plot_type = type, outcome_var = "Outcome")
    expect_silent(ggplot2::ggplot_build(p))
  }
  expect_silent(ggplot2::ggplot_build(PlotFeatureHeatmap(df_test, c("x","y"))))
  expect_silent(ggplot2::ggplot_build(PlotFeatureGroupComparisons(df_test,c("x","y"),"Group")))
  expect_silent(ggplot2::ggplot_build(PlotFeatureTrajectories(df_test, c("x","y"),"Group","Visit")))
})

test_that("UMAP and t-SNE preserve rows and only UMAP projects", {
  skip_if_not_installed("uwot")
  skip_if_not_installed("Rtsne")
  set.seed(5)
  df_train <- as.data.frame(matrix(rnorm(200), 40))
  vars_x <- names(df_train)
  df_train$Age <- NA_real_
  df_train$V1[2] <- NA
  u <- CreateUMAPObj(df_train, vars_x, n_neighbors = 6)
  t_fit <- CreateTSNEObj(df_train, vars_x, perplexity = 5)
  for (obj in list(u,t_fit)) {
    expect_equal(obj$Preprocessing$N,39)
    expect_true(all(is.na(obj$Scores[2, ])))
    expect_s3_class(PlotEmbedding(obj),"ggplot")
  }
  expect_error(ProjectUMAP(df_train,t_fit),"UMAPObj")
  expect_error(ProjectUMAP(df_train[-1],u),"not columns")
  one <- ProjectUMAP(df_train[1,,drop=FALSE],u)
  expect_equal(nrow(one$Scores),1)
  a <- ProjectUMAP(df_train[1:6, ],u)
  b <- ProjectUMAP(df_train[1:6, rev(vars_x)],u)
  expect_equal(a$Scores,b$Scores)
  expect_true(all(is.finite(as.matrix(a$Scores[-2, ]))))
})

test_that("shared pathway labels, limits and isolated nodes are retained", {
  expect_equal(FormatLeadingEdgeMembers(list(c("a","b","a",NA),character())), c("a; b",""))
  limits <- CalculatePathwayLimits(data.frame(X = c(-2,1), N = c(4,6)), "X", size_var = "N")
  expect_equal(limits$x_limits, c(-2,1))
  expect_equal(limits$size_limits, c(0,6))
  skip_if_not_installed("igraph")
  skip_if_not_installed("ggraph")
  net <- list(nodes = data.frame(PathwayID = c("x","y","z")),
              edges = data.frame(Source = "x", Target = "y", Similarity = .3))
  expect_equal(nrow(ggplot2::ggplot_build(PlotPathwayOverlapNetwork(net))$data[[2]]),3)
})
