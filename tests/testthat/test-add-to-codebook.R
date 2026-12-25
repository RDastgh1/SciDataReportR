test_that("Codebook_AddVariable populates existing user-defined columns", {
  df_codebook <- data.frame(
    Variable = "sex",
    Label = "Sex assigned at birth",
    Type = "Double",
    Domain = "Clinical",
    stringsAsFactors = FALSE
  )

  actual <- Codebook_AddVariable(
    df_codebook,
    "age",
    "Age at enrollment",
    "Double",
    Domain = "Clinical"
  )

  expect_identical(names(actual), names(df_codebook))
  expect_identical(actual$Domain[[2]], "Clinical")
})

test_that("Codebook_AddVariable warns and creates new user-defined columns", {
  df_codebook <- data.frame(Variable = "sex", stringsAsFactors = FALSE)

  expect_warning(
    actual <- Codebook_AddVariable(df_codebook, "age", Domain = "Clinical"),
    "not an existing codebook column"
  )

  expect_identical(names(actual), c("Variable", "Label", "Domain"))
  expect_true(is.na(actual$Domain[[1]]))
  expect_identical(actual$Domain[[2]], "Clinical")
})

test_that("Codebook_AddVariable validates the codebook and VariableName", {
  expect_error(Codebook_AddVariable(list(), "age"), "data frame")
  expect_error(Codebook_AddVariable(data.frame(x = 1), "age"), "Variable")

  df_codebook <- data.frame(Variable = "age", stringsAsFactors = FALSE)
  expect_error(Codebook_AddVariable(df_codebook, NA_character_), "non-missing")
  expect_error(Codebook_AddVariable(df_codebook, " "), "non-empty")
  expect_error(Codebook_AddVariable(df_codebook, "age"), "already exists")
})

test_that("Codebook_AddVariable validates custom field inputs and standard-field collisions", {
  df_codebook <- data.frame(Variable = "age", stringsAsFactors = FALSE)

  expect_error(Codebook_AddVariable(df_codebook, "sex", "a", Domain = c("A", "B")), "single atomic")
  expect_error(Codebook_AddVariable(df_codebook, "sex", "a", Domain = list("A")), "single atomic")
  expect_error(Codebook_AddVariable(df_codebook, "sex", "a", "Double", Type = "Double"), "formal")
})

test_that("Codebook_AddVariable warns for unseen values and storage type mismatches", {
  df_codebook <- data.frame(
    Variable = c("sex", "site"),
    Type = c("Categorical", "Categorical"),
    Recode = c(1, 1),
    Exclude = c(FALSE, TRUE),
    stringsAsFactors = FALSE
  )

  expect_warning(
    Codebook_AddVariable(
      df_codebook,
      "age",
      VariableType = "Double"
    ),
    "`Type` has not previously appeared"
  )
  expect_warning(
    Codebook_AddVariable(df_codebook, "age_recode", VariableRecode = 4),
    "`Recode` has not previously appeared"
  )
  expect_warning(
    actual <- Codebook_AddVariable(df_codebook, "age_exclude", VariableExclude = 3),
    "`Exclude` has not previously appeared"
  )
  expect_warning(
    Codebook_AddVariable(
      df_codebook,
      "age_2",
      VariableRecode = "1"
    ),
    "different storage type"
  )
  expect_identical(actual$Exclude[[3]], 3)
  expect_type(actual$Exclude, "double")
})

test_that("Codebook_AddVariable accepts values when the old reference column is all missing", {
  df_codebook <- data.frame(
    Variable = "age",
    Recode = NA_real_,
    stringsAsFactors = FALSE
  )

  expect_no_warning(Codebook_AddVariable(df_codebook, "sex", VariableRecode = 4))
})

test_that("Codebook_AddVariable creates supplied legacy fields and supports CB", {
  df_codebook <- data.frame(Variable = "age", stringsAsFactors = FALSE)

  actual <- Codebook_AddVariable(df_codebook, "sex", VariableRecode = 1)
  expect_true("Recode" %in% names(actual))
  expect_identical(actual$Recode[[2]], 1)

  expect_warning(
    actual_deprecated <- Codebook_AddVariable(CB = df_codebook, VariableName = "sex"),
    "deprecated"
  )
  expect_identical(actual_deprecated$Variable[[2]], "sex")
})

test_that("Codebook_AddVariable recycles metadata and appends rows in order", {
  df_codebook <- data.frame(Variable = "old", Label = "Old", Type = "Double", Category = "Sleep", Source = "file.xlsx")
  actual <- suppressWarnings(Codebook_AddVariable(
    df_codebook, c("a", "b", "c"), c("Alpha", NA, "Gamma"),
    c("Double", "Double", "Double"), "Sleep", Source = "file.xlsx",
    Units = c("hours", "minutes", "points"), Definition = "Definition"
  ))
  expect_identical(actual$Variable, c("old", "a", "b", "c"))
  expect_identical(actual$Label, c("Old", "Alpha", "b", "Gamma"))
  expect_identical(actual$Category, rep("Sleep", 4))
  expect_identical(actual$Source, rep("file.xlsx", 4))
  expect_identical(actual$Units, c(NA_character_, "hours", "minutes", "points"))
  expect_identical(actual$Definition, c(NA_character_, rep("Definition", 3)))
  expect_identical(names(actual), c(names(df_codebook), "Units", "Definition"))
})

test_that("Codebook_AddVariable validates vector lengths and variable names", {
  df_codebook <- data.frame(Variable = c("old", "other"))
  expect_error(Codebook_AddVariable(df_codebook, c("a", "b", "c"), VariableType = c("A", "B")), "VariableType")
  expect_error(Codebook_AddVariable(df_codebook, c("a", "b", "c"), Units = c("A", "B")), "Units")
  expect_error(Codebook_AddVariable(df_codebook, c("a", "a")), "duplicated.*a")
  expect_error(Codebook_AddVariable(df_codebook, c("old", "new", "other")), "old, other")
  expect_error(Codebook_AddVariable(df_codebook, character()), "non-empty")
  expect_error(Codebook_AddVariable(df_codebook, c("a", NA_character_)), "non-missing")
})

test_that("Codebook_AddVariable aggregates warnings and retains type warnings", {
  df_codebook <- data.frame(Variable = "old", Type = "Double", Category = "Sleep", stringsAsFactors = FALSE)
  warning_log <- new.env(parent = emptyenv())
  warning_log$messages <- character()
  withCallingHandlers(
    Codebook_AddVariable(df_codebook, c("a", "b", "c"), VariableType = c("New", "Other", "New"), Units = c("x", "y", "z"), Source = "file"),
    warning = function(w) {
      warning_log$messages <- c(warning_log$messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  warnings <- warning_log$messages
  expect_length(warnings, 3)
  expect_equal(sum(grepl("not an existing codebook column", warnings, fixed = TRUE)), 2)
  expect_equal(sum(grepl("has not previously appeared", warnings, fixed = TRUE)), 1)
  expect_match(warnings[grepl("has not previously appeared", warnings, fixed = TRUE)], "New, Other", fixed = TRUE)
  expect_no_warning(Codebook_AddVariable(df_codebook, c("a", "b"), VariableType = c("New", "Other"), WarnNewValues = FALSE))
  expect_warning(Codebook_AddVariable(df_codebook, c("a", "b"), VariableType = c(1, 2), WarnNewValues = FALSE), "different storage type")
})
