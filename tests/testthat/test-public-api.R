test_that("retired functions and internal helpers are private", {
  hidden <- c("PrepNumericData", "PlotClusterDiagnostic", "SOMMapSupport",
              "ReValueFactors", "UpdateDataDictionary", "calculate_pathway_results",
              "PlotPathway_KT", "CreatePathwayPlot_KT")
  exports <- getNamespaceExports("SciDataReportR")
  expect_false(any(hidden %in% exports))
  expect_true(all(c("KeepEnv", "InsertValues", "RemoveString") %in% exports))
})

test_that("deprecated names stay callable and point to current functions", {
  replacements <- c(
    BuildFeatureWGCNA = "WGCNA_CreateObject",
    CalcMScore = "MScore_CreateObject", CalcZScore = "ZScore_CreateObject",
    CreateMCATable = "MCA_CreateObject", CreateNormativeTScores = "NormativeTScore_CreateModel",
    CreatePCATable = "PCA_CreateObject",
    CreateSOMClusterModel = "CreateClusterModel_SOM_MClust", CreateZScorePlot = "PlotZScore",
    Make_DataDictionary = "Codebook_MakeDictionary", Pipeline_SOM_MClust = "CreateClusterModel_SOM_MClust",
    Pipeline_SOMClust = "CreateClusterModel_SOM_MClust", plotForestFromTable = "PlotForestFromTable",
    ZScore_Plot = "PlotZScore",
    Project_SOMClust = "Cluster_Project", Project_ZScore = "ZScore_Project",
    ProjectSOMCluster = "Cluster_Project", UnivariateRegressionTable = "MakeUnivariateRegressionTable"
  )
  exports <- getNamespaceExports("SciDataReportR")
  expect_true(all(c(names(replacements), replacements) %in% exports))
  for (old in names(replacements)) {
    f <- getExportedValue("SciDataReportR", old)
    expect_true(replacements[[old]] %in% all.names(body(f)), info = old)
    expect_match(paste(deparse(body(f)), collapse = " "), "deprecate_(warn|soft)")
  }
  expect_identical(formals(BuildFeatureWGCNA), formals(WGCNA_CreateObject))

  path <- system.file("rmarkdown/templates/quarto/skeleton", package = "SciDataReportR",
                      mustWork = TRUE)
  for (file in c("skeleton.qmd", "EDATemplate.qmd")) {
    text <- paste(readLines(file.path(path, file)), collapse = "\n")
    expect_match(text, "PCA_CreateObject(", fixed = TRUE)
    for (old in names(replacements)) expect_false(grepl(old, text, fixed = TRUE), info = old)
  }
})

test_that("insertion uses the first matching anchor and keeps value order", {
  vars_Input <- c("a", "b", "b")
  expect_identical(InsertValues(vars_Input, c("x", "y"), "b"), c("a", "b", "x", "y", "b"))
  expect_identical(InsertValues(vars_Input, "x", "b", "before"), c("a", "x", "b", "b"))
  expect_error(InsertValues(vars_Input, "x", "z"), "not found")
  expect_error(InsertValues(vars_Input, "x", c("a", "b")), "one nonmissing")
})

test_that("legacy dictionary updates handle no additions and retain metadata", {
  df_Book <- data.frame(Variable = "x", Label = "Age", Category = "Clinical")
  df_Data <- data.frame(x = 1:3)
  out <- UpdateDataDictionary(df_Book, df_Data)
  expect_identical(out$NewDataDictionary, df_Book)
  expect_equal(nrow(out$NewAdditions), 0)
  df_Data$y <- 4:6
  out <- UpdateDataDictionary(df_Book, df_Data)
  expect_equal(out$NewDataDictionary$Label, c("Age", "y"))
  expect_equal(out$NewDataDictionary$Category, c("Clinical", NA))
})

test_that("numeric preparation identifies missing fields and bad input", {
  df_Data <- data.frame(x = factor(c("4", "6", NA)), y = c(Inf, 3, NaN))
  expect_error(PrepNumericData(df_Data, c("x", "z")), "Unknown columns: z")
  expect_equal(PrepNumericData(df_Data), data.frame(x = c(4, 6, NA), y = c(NA, 3, NA)))
  df_Data$z <- c("1", "bad", NA)
  expect_error(PrepNumericData(df_Data), "in 'z'")
})

test_that("both negative membership operators work without deprecation warnings", {
  withr::local_options(list(lifecycle_verbosity = "warning"))
  expect_true(all(c("%notin%", "%!in%") %in% getNamespaceExports("SciDataReportR")))
  vars_Data <- c("age", "score", NA_character_, "score")
  vars_Codebook <- c("age", "sex")
  expect_silent(result <- vars_Data %!in% vars_Codebook)
  expect_identical(result, !(vars_Data %in% vars_Codebook))
  expect_identical(result, vars_Data %notin% vars_Codebook)
})
