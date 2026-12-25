test_that("split codes, missing values and source-only variables survive a merge", {
  df_A <- data.frame(Variable = "severity", Type = "Ordinal", Recode = "Yes",
    Code = c("2 => Mild", "1:Severe", "1:Severe"), MissingCode = c("-9", "-8", "-8"))
  df_B <- data.frame(Variable = c("other", "severity"), Code = c(NA, "2=Mild;1=Severe"))
  books <- list(A = df_A, B = df_B)
  merged <- Codebook_Merge(books, strict = TRUE)
  expect_equal(nrow(merged$ConflictReport), 0L)
  expect_equal(merged$Codebook$Variable, c("severity", "other"))
  expect_equal(merged$Codebook$Code[1], "2=Mild;1=Severe")
  expect_equal(merged$Codebook$MissingCode[1], "-9,-8")
  df_Inputs <- data.frame(severity = c(1, 2, -9, -8), other = 1:4)
  severity <- RevalueData(df_Inputs, merged$Codebook)$RevaluedData$severity
  expect_equal(levels(severity), c("Mild", "Severe"))
  expect_true(is.ordered(severity))
  expect_equal(as.character(severity), c("Severe", "Mild", NA, NA))
  expect_identical(books$A, df_A)
})

test_that("source conflicts identify the original rows and cross-source conflicts require review", {
  df_A <- data.frame(Variable = "severity", Type = "Ordinal", Code = c("0=None", "0=Mild"))
  expect_error(Codebook_Merge(list(A = df_A)), "A, severity, rows 1, 2.*code 0")
  expect_error(Codebook_MergeApp(list(A = df_A)), "A, severity, rows 1, 2")
  df_A$Code <- c("0=None;1=Mild", "1=Mild;0=None")
  expect_error(Codebook_Merge(list(A = df_A)), "ordinal level order")
  df_A$Type[2] <- "Continuous"
  expect_error(Codebook_Merge(list(A = df_A)), "conflicting Type")
  df_A$Variable[2] <- " "
  expect_error(Codebook_Merge(list(A = df_A)), "missing Variable in rows 2")
  books <- list(A = data.frame(Variable = "x", Label = "First"),
                B = data.frame(Variable = "x", Label = "Second"))
  expect_warning(Codebook_Merge(books), "unresolved")
  expect_error(Codebook_Merge(books, strict = TRUE), "Unresolved")
})

test_that("app preview, downloaded CSV and scripted merge apply the same rules", {
  skip_if_not_installed("shiny")
  books <- list(A = data.frame(Variable = "x", Label = "First", Type = "Double"),
    B = data.frame(Variable = "x", Label = "Second", Type = "Continuous"),
    C = data.frame(Variable = "y", Label = "Other", Type = "Ordinal",
      Code = c("2=Mild", "1=Severe")),
    D = data.frame(Variable = "y", Label = "Other", Type = "Ordinal", Code = "2=Mild;1=Severe"))
  app <- Codebook_MergeApp(books)
  shiny::testServer(app$serverFuncSource(), {
    session$flushReact()
    expect_equal(nrow(harmonization_display()), 1L)
    session$setInputs(harmonization_table_rows_selected = 1)
    session$setInputs(resolution_choice = "Second", save_resolution = 1)
    df_Script <- Codebook_Merge(books, Rules = merge_rules(), strict = TRUE)$Codebook
    expect_equal(df_Script$Label, c("Second", "Other"))
    expect_equal(df_Script$Code[2], "2=Mild;1=Severe")
    expect_equal(merged_preview(), df_Script)
    expect_equal(utils::read.csv(output$download_merged), as.data.frame(df_Script))
  })
})
