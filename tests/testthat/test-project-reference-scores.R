test_that("M-score projection uses the fitted median, MAD and ranks", {
  df_Base <- data.frame(x = c(1, 3, 5, 7, 9), same = 1,
                        pain = ordered(c("a", "b", "c", "b", "c")))
  fit <- MScore_CreateObject(df_Base, names(df_Base), constant = 1, ReturnCombinedData = FALSE)
  expect_equal(MScore_Project(df_Base, fit)$Scores, fit$Scores)
  df_New <- data.frame(x = c(9, 11, NA), same = 2, M_x = 1:3,
                       pain = factor(c("c", "a", "b"), levels = c("c", "b", "a")))
  out <- MScore_Project(df_New, fit)
  expect_identical(out$CombinedData[names(df_New)], df_New)
  expect_identical(out$ScoreNames, c("M_x_2", "M_same", "M_pain"))
  expect_equal(out$Scores$M_x_2, c(2, 3, NA))
  expect_equal(as.numeric(out$Scores$M_pain), c(1, -1, 0))
  expect_identical(attr(out$Scores$M_pain, "scidr_ordinal_score_source"), "rank")
  expect_true(all(is.na(out$Scores$M_same)))
  expect_identical(out$Parameters, fit$Parameters)
  expect_equal(out$Diagnostics$Overview$ExcludedRows, 0L)
  expect_null(MScore_Project(df_New, fit, FALSE)$CombinedData)
  expect_error(MScore_Project(df_New["x"], fit), "reference measurements")
  expect_error(MScore_Project(transform(df_New, pain = "new"), fit), "Unknown ordinal")
  expect_error(MScore_Project(df_New, list()), "MScore_CreateObject")
  for (center in c(FALSE, TRUE)) for (scale in c(FALSE, TRUE)) {
    model <- MScore_CreateObject(df_Base, "x", center = center, scale = scale)
    expect_equal(MScore_Project(df_Base, model)$Scores, model$Scores)
  }
})

test_that("MCA projection uses original categories and accounts for every row", {
  skip_if_not_installed("FactoMineR")
  df_Base <- data.frame(a = factor(c("yes", NA, "no", "yes", "no", "yes")),
                        b = c("yes", "yes", "yes", "no", "no", "no"))
  for (n in 1:2) {
    fit <- MCA_CreateObject(df_Base, c("a", "b"), n_components = n, ReturnCombinedData = FALSE)
    out <- MCA_Project(df_Base, fit)
    expect_equal(fit$Diagnostics$Overview$InputRows, nrow(df_Base))
    expect_equal(out$Diagnostics$Overview$ExcludedRows, 0L)
    expect_equal(unname(out$Scores$coord), unname(fit$Scores$coord), tolerance = 1e-8)
    expect_equal(unname(out$Scores$cos2), unname(fit$Scores$cos2), tolerance = 1e-8)
    df_New <- df_Base[c(4, 2, 1), c("b", "a")]
    df_New$a <- factor(df_New$a, levels = c("yes", "no", "unused"))
    df_New[["Dim 1"]] <- 1:3
    projected <- MCA_Project(df_New, fit)
    expect_identical(projected$CombinedData[names(df_New)], df_New)
    expect_equal(projected$ScoreNames[1], "Dim 1_2")
    expect_equal(unname(projected$Scores$coord),
                 unname(fit$Scores$coord[c(4, 2, 1), , drop = FALSE]), tolerance = 1e-8)
    expect_null(MCA_Project(df_New, fit, FALSE)$CombinedData)
    expect_equal(unname(MCA_Project(df_Base[1, ], fit)$Scores$coord),
                 unname(fit$Scores$coord[1, , drop = FALSE]), tolerance = 1e-8)
  }
  df_New$b[1] <- NA
  expect_warning(partial <- MCA_Project(df_New, fit), "missing values")
  expect_true(all(is.na(partial$Scores$coord[1, ])))
  expect_equal(unname(partial$ExcludedRows), 1L)
  expect_equal(unname(partial$Diagnostics$ExcludedRows), 1L)
  expect_error(MCA_Project(transform(df_Base, b = "maybe"), fit), "Unknown category in b")
  expect_error(MCA_Project(df_Base["b"], fit), "fitted MCA variables")
  expect_error(MCA_Project(df_Base, list()), "CategoryMap")
})
