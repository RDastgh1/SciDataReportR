test_that("RevalueData flags unrecognized Recode values", {
  df_Test <- data.frame(Status = c(0, 1))
  df_Codebook <- data.frame(
    Variable = "Status",
    Recode = "yess",
    Code = "0=No;1=Yes",
    Type = "Categorical"
  )

  out <- RevalueData(df_Test, df_Codebook)

  expect_true(any(grepl("Status: Unrecognized Recode value 'yess'", out$warninglist, fixed = TRUE)))
  expect_equal(out$errors, data.frame(Variable = character(), Error = character()))
})

test_that("RevalueData identifies the variable that fails", {
  df_Test <- data.frame(Bad = c(0, 1), Good = c(1, 2))
  df_Codebook <- data.frame(
    Variable = c("Bad", "Good"),
    Recode = c("Yes", "No"),
    Code = c("0=No;1=Yes", NA_character_),
    Type = c("Categorical", "Double")
  )

  testthat::local_mocked_bindings(
    set_labels = function(...) stop("Invalid codebook mapping"),
    .package = "sjlabelled"
  )

  expect_error(RevalueData(df_Test, df_Codebook), "Error revaluing variable 'Bad'")

  out <- RevalueData(
    df_Test,
    df_Codebook,
    on_error = "warn"
  )

  expect_equal(out$errors$Variable, "Bad")
  expect_true(grepl("Invalid codebook mapping", out$errors$Error, fixed = TRUE))
  expect_true(any(grepl("Error revaluing variable 'Bad'", out$warninglist, fixed = TRUE)))
  expect_equal(out$RevaluedData$Good, c(1, 2))
})
test_that("RevalueData needs only a Variable column in the codebook", {
  df <- data.frame(year = c(2005L, 2007L), hours = c(7, 99))
  codebook <- data.frame(
    Variable = c("year", "hours"),
    Label = c("Cycle", "Sleep hours"),
    MissingCode = c(NA, "77,99")
  )

  result <- RevalueData(df, codebook)$RevaluedData

  expect_identical(result$year, c(2005L, 2007L), ignore_attr = TRUE)
  expect_identical(attr(result$year, "label"), "Cycle")
  expect_equal(result$hours, c(7, NA), ignore_attr = TRUE)

  minimal <- RevalueData(df, data.frame(Variable = "year"))$RevaluedData
  expect_identical(minimal$year, c(2005L, 2007L))
})

test_that("numeric codes use the printed factor values, including missing codes", {
  df_Map <- data.frame(Variable = "x", Type = "Categorical", Recode = "yes",
    Code = "0=No; 1=Yes", MissingCode = "99", Label = "Response")
  codes <- c(0, 1, 99, NA, 0)
  for (x in list(codes, as.character(codes), factor(codes),
                 ordered(codes, levels = c(99, 1, 0)))) {
    result <- RevalueData(data.frame(x = x), df_Map)
    expect_identical(as.character(result$RevaluedData$x), c("No", "Yes", NA, NA, "No"))
    expect_identical(attr(result$RevaluedData$x, "label"), "Response")
    expect_length(result$warninglist, 0L)
  }
  df_Raw <- data.frame(x = factor(c("10", "20", "10")))
  df_Map <- data.frame(Variable = "x", Type = "Double")
  expect_identical(RevalueData(df_Raw, df_Map)$RevaluedData$x, c(10, 20, 10))
})

test_that("conversion failures leave the original column intact in warn mode", {
  df_Raw <- data.frame(x = factor(c("0", "1", "99", "2")), age = c("42", "99", "36", "25"))
  df_Map <- data.frame(Variable = c("x", "age"), Type = c("Categorical", "Double"),
    Recode = c("yes", "no"), Code = c("0=No; 1=Yes", NA), MissingCode = "99")
  expect_error(RevalueData(df_Raw, df_Map), "x.*missing")
  result <- RevalueData(df_Raw, df_Map, on_error = "warn")
  expect_identical(result$RevaluedData$x, df_Raw$x)
  expect_identical(result$RevaluedData$age, c(42, NA, 36, 25))
  expect_identical(result$errors$Variable, "x")
  expect_false("x" %in% result$recodedvars)
  df_Map$Code[1] <- "0=No; 1=Yes; 0=Maybe"
  expect_error(RevalueData(df_Raw, df_Map), "more than one label")
  expect_error(RevalueData(data.frame(age = c("42", "<1")), df_Map), "age.*converted")
})

test_that("a codebook keeps unobserved responses and one row per labelled variable", {
  skip_if_not_installed("haven")
  x <- haven::labelled(c(0, 2, NA, 2), labels = c(No = 0, Maybe = 1, Yes = 2))
  df_Raw <- data.frame(x = x)
  df_Book <- Codebook_CreateTemplate(df_Raw)
  expect_identical(df_Book$Variable, "x")
  expect_identical(df_Book$Code, "0=No; 1=Maybe; 2=Yes")
  response <- RevalueData(df_Raw, df_Book)$RevaluedData$x
  expect_identical(levels(response), c("No", "Maybe", "Yes"))
  expect_identical(as.character(response), c("No", "Yes", NA, "Yes"))
  df_Raw$y <- haven::labelled(c(1, 2, 1, 2), labels = c(High = 2, Low = 1))
  df_Raw$date <- as.Date("2026-01-01") + 1:4
  df_Raw$severity <- ordered(1:4)
  df_Book <- Codebook_CreateTemplate(df_Raw)
  expect_identical(df_Book$Variable, names(df_Raw))
  expect_identical(df_Book$Code[2], "2=High; 1=Low")
  expect_equal(as.character(df_Book$Type), c("Categorical", "Categorical", "Date", "Ordinal"))
  expect_identical(as.character(RevalueData(df_Raw, df_Book)$RevaluedData$y),
    c("Low", "High", "Low", "High"))
})
