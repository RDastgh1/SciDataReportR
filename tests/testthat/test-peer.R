test_that("PEER retains rows and projects from saved weights", {
  skip_if_not_installed("peer")
  set.seed(75)
  df_all <- as.data.frame(matrix(rnorm(800), 80, 10))
  vars_x <- names(df_all)
  signal <- rnorm(80)
  df_all[1:5] <- df_all[1:5] + signal * 3
  df_all$Age <- rnorm(80)
  df_all$Outcome <- NA_real_
  df_all$V2[2] <- NA
  df_train <- df_all[1:60, ]
  attr(df_train$V1, "label") <- "First feature"
  fit <- PEER_CreateObject(df_train, vars_x, 2, covariates = "Age")
  expect_equal(fit$Preprocessing$N, 59)
  expect_true(all(is.na(fit$Scores[2, ])))
  expect_equal(fit$LoadingTable$Label[1], "First feature")
  expect_gt(max(abs(stats::cor(fit$Scores[-2, ], signal[1:60][-2]))), 0.8)
  for (p in list(fit$p_relevance, fit$Lollipop, fit$p_convergence)) {
    expect_silent(ggplot2::ggplot_build(p))
  }
  saved <- unserialize(serialize(fit, NULL))
  df_new <- df_all[61:80, rev(names(df_all))]
  pred <- PEER_Project(df_new, PEERInput = saved)
  m <- fit$Model
  x <- scale(as.matrix(df_new[c(vars_x, "Age")]), center = m$Center, scale = m$Scale)
  residual <- x[, vars_x] - x[, "Age", drop = FALSE] %*% t(m$Known)
  a <- rbind(sqrt(m$Precision) * m$Weights, diag(2))
  b <- rbind(sqrt(m$Precision) * t(residual), matrix(0, 2, 20))
  expect_equal(unname(as.matrix(pred$Scores)), unname(t(qr.solve(a, b))))
  expect_equal(PEER_Project(df_new[1, ], PEERInput = saved)$Scores, pred$Scores[1, ])
  expect_error(PEER_Project(df_new[-3], PEERInput = saved), "numeric")
  fit2 <- PEER_CreateObject(df_all, vars_x, 1)
  expect_equal(ncol(fit2$Scores), 1)
  expect_error(PEER_CreateObject(df_all, vars_x, 1, MissingDataStrategy = "stop"), "Missing")
})

test_that("projection is separate and preserves excluded rows without peer", {
  expect_false("PEERObj" %in% names(formals(PEER_CreateObject)))
  model <- list(Center = c(A = 1, B = 2), Scale = c(A = 2, B = 1),
                Weights = matrix(c(1, 2), 2, dimnames = list(c("A", "B"), "PEER1")),
                Known = matrix(numeric(), 2, 0), Precision = c(1, 1))
  fit <- list(Mode = "fit", Model = model, VarsUsed = c("A", "B"),
              Preprocessing = list(MissingDataStrategy = "complete_cases"))
  df_new <- data.frame(B = c(4, NA), A = c(5, 2))
  result <- PEER_Project(df_new, PEERInput = fit)
  expect_s3_class(result, "ProjectPEERObj")
  expect_equal(result$Scores$PEER1, c(1, NA))
  expect_equal(result$Preprocessing$ExcludedRows, 2)
  expect_identical(result$CombinedData[c("B", "A")], df_new)
  expect_error(PEER_Project(df_new, result), "fitted")
  fit$ScoreNames <- "PEER1_2"
  fit$CombinedData <- df_new
  compact <- PEER_Project(df_new, fit, ReturnCombinedData = FALSE)
  expect_identical(names(compact$Scores), "PEER1_2")
  expect_null(compact$CombinedData)
  expect_null(compact$PEERObj$CombinedData)
  expect_identical(fit$CombinedData, df_new)
  fit$Preprocessing$MissingDataStrategy <- "stop"
  expect_error(PEER_Project(df_new, fit), "Missing")
})
