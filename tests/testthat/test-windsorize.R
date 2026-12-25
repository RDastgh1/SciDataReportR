test_that("Winsorize applies IQR limits to the requested side", {
  x <- c(-100, 0:10, 100, NA_real_)

  both <- Winsorize(x, method = "iqr", iqrlim = 1.5)
  right <- Winsorize(x, method = "iqr", iqrlim = 1.5, side = "right")
  left <- Winsorize(x, method = "iqr", iqrlim = 1.5, side = "left")

  expect_equal(both, Winsorize(x, method = "iqr", iqrlim = 1.5, side = "both"))
  expect_equal(both, c(-7, 0:10, 17, NA_real_))
  expect_equal(right, c(-100, 0:10, 17, NA_real_))
  expect_equal(left, c(-7, 0:10, 100, NA_real_))
})

test_that("Winsorize applies SD limits to the requested side", {
  x <- c(-100, 0:10, 100, NA_real_)
  valid_x <- x[!is.na(x)]
  lower <- mean(valid_x) - stats::sd(valid_x)
  upper <- mean(valid_x) + stats::sd(valid_x)

  both <- Winsorize(x, method = "sd", sdlim = 1)
  right <- Winsorize(x, method = "sd", sdlim = 1, side = "right")
  left <- Winsorize(x, method = "sd", sdlim = 1, side = "left")

  expect_equal(both, pmin(pmax(x, lower), upper))
  expect_equal(right, ifelse(x > upper, upper, x))
  expect_equal(left, ifelse(x < lower, lower, x))
  expect_true(is.na(right[length(right)]))
  expect_true(is.na(left[length(left)]))
})

test_that("Winsorize validates side", {
  expect_error(Winsorize(1:10, side = "upper"), "side must be")
  expect_error(Winsorize(1:10, side = NA_character_), "side must be")
  expect_error(Winsorize(1:10, side = c("both", "right")), "side must be")
})

test_that("detailed winsorization identifies the original rows and applied limits", {
  x <- setNames(c(NA, -100, 0:10, 100), letters[1:14])
  review <- Winsorize(x, method = "iqr", ReturnDetailed = TRUE)
  expect_identical(review$Values, Winsorize(x, method = "iqr"))
  expect_identical(review$Thresholds, c(Lower = -7, Upper = 17))
  expect_identical(review$NChanged, 2L)
  expect_identical(review$Method, "iqr")
  expect_identical(review$Side, "both")
  expect_identical(review$Changes, data.frame(
    Row = c(2L, 14L), Original = c(-100, 100),
    Winsorized = c(-7, 17), Side = c("left", "right")
  ))
  for (method in c("sd", "iqr")) {
    for (side in c("left", "right")) {
      review <- Winsorize(x, sdlim = 1, method = method, side = side, ReturnDetailed = TRUE)
      expect_identical(review$Values, Winsorize(x, sdlim = 1, method = method, side = side))
      expect_identical(review$Changes$Side, side)
      expect_true(is.na(review$Thresholds[if (side == "left") "Upper" else "Lower"]))
      expect_equal(review$Changes$Winsorized, unname(review$Thresholds[!is.na(review$Thresholds)]))
    }
  }
})

test_that("unchanged values and undefined limits have an empty change log", {
  for (x in list(numeric(), NA_real_, c(NA, 3), c(4, 4, 4), c(1, 2, 3))) {
    for (method in c("sd", "iqr")) {
      review <- Winsorize(x, method = method, ReturnDetailed = TRUE)
      expect_identical(review$Values, Winsorize(x, method = method))
      expect_identical(review$NChanged, 0L)
      expect_identical(nrow(review$Changes), 0L)
      expect_type(review$Changes$Side, "character")
    }
  }
  for (value in list(NULL, NA, 1, "yes", c(TRUE, FALSE))) {
    expect_error(Winsorize(1:5, ReturnDetailed = value), "ReturnDetailed")
  }
})
