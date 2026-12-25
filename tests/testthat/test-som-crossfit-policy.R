test_that("cross-fitting is required and alternate distance references are removed", {
  object <- list(DataWithClusters = tibble::tibble(SOM_Distance_CrossFit = c(.1, NA_real_, .2)))
  expect_true(.SOMRequireCrossFit(object))
  object$DataWithClusters$SOM_Distance_CrossFit[] <- NA_real_
  expect_error(.SOMRequireCrossFit(object), "refit.*cross-fitting")
  object$DataWithClusters$SOM_Distance_CrossFit <- NULL
  expect_error(.SOMRequireCrossFit(object), "refit.*cross-fitting")
  expect_false("distance_reference" %in% names(formals(Cluster_Project.Pipeline_SOM_MClust)))
  expect_false(exists(".SOMLeaveOneOutDistances", envir = asNamespace("SciDataReportR"), inherits = FALSE))
})
