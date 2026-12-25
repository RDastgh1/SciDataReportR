test_that("Merge_Detail prints kable sections for a problematic merge", {
  baseline <- data.frame(
    id = 1:5,
    age = c(50, 61, 45, 58, 63),
    sex = c("F", "M", "F", "F", "M")
  )
  labs <- data.frame(
    id = c(1, 2, 2, 6),
    sex = c("F", "M", "M", "F"),
    glucose = c(90, 110, 115, 100)
  )

  m <- Merge_SafeMerge(baseline, labs, by = "id", name = "Messy merge")

  output <- paste(capture.output(Merge_Detail(m, top_n = 3)), collapse = "\n")

  expect_match(output, "Messy merge: validation checks")
  expect_match(output, "keys only in left data")
  expect_match(output, "keys only in right data")
  expect_match(output, "overlapping non-key variables")

  expect_invisible(Merge_Detail(m))
})

test_that("Merge_Detail skips empty sections", {
  baseline <- data.frame(id = 1:4, age = c(50, 61, 45, 58))
  labs <- data.frame(id = 1:4, glucose = c(90, 110, 100, 95))

  m <- Merge_SafeMerge(baseline, labs, by = "id", name = "Clean merge")

  output <- paste(capture.output(Merge_Detail(m)), collapse = "\n")

  expect_match(output, "Clean merge: validation checks")
  expect_no_match(output, "keys only in left data")
  expect_no_match(output, "keys only in right data")
  expect_no_match(output, "overlapping non-key variables")
  expect_no_match(output, "suspicious duplicate-variable conflicts")
})

test_that("Merge_Detail rejects invalid input", {
  expect_error(Merge_Detail(list(data = 1)), "Merge_SafeMerge")

  baseline <- data.frame(id = 1:4, age = c(50, 61, 45, 58))
  labs <- data.frame(id = 1:4, glucose = c(90, 110, 100, 95))
  m <- Merge_SafeMerge(baseline, labs, by = "id", name = "Clean merge")

  expect_error(Merge_Detail(m, top_n = 0), "positive")
})
