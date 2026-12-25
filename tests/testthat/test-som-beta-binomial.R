test_that("beta-binomial upper tails match finite sums and binomial limits", {
  for (size in c(1L, 7L, 30L)) {
    for (observed in unique(c(0L, 1L, size))) {
      for (shapes in list(c(.2, 9.8), c(2, 5), c(12, .5))) {
        x <- seq.int(observed, size)
        direct <- sum(exp(lchoose(size, x) + lbeta(x + shapes[1], size - x + shapes[2]) -
          lbeta(shapes[1], shapes[2])))
        expect_equal(.SOMBetaBinomialTail(observed, size, shapes[1], shapes[2]), direct,
          tolerance = 1e-11)
      }
    }
  }
  target <- stats::pbinom(8, 30, .2, lower.tail = FALSE)
  errors <- vapply(c(100, 10000, 100000000), function(n)
    abs(.SOMBetaBinomialTail(9, 30, .2 * n, .8 * n) - target), numeric(1))
  expect_true(all(diff(errors) < 0))
  expect_lt(tail(errors, 1), 1e-7)
})

test_that("beta-binomial log tails stay stable at large sizes and zero-rate limits", {
  tiny <- .SOMBetaBinomialTail(20000L, 20000L, 1, 10000, log_p = TRUE)
  exact <- lbeta(20001, 10000) - lbeta(1, 10000)
  expect_true(is.finite(tiny))
  expect_lt(tiny, log(.Machine$double.xmin))
  expect_equal(tiny, exact, tolerance = 1e-9)
  expect_equal(.SOMBetaBinomialTail(20000L, 20000L, 100, 1), 100 / 20100,
    tolerance = 1e-8)
  expect_equal(.SOMBetaBinomialTail(0, 20000, .01, 10), 1)
  expect_equal(.SOMBetaBinomialTail(0, 0, 0, 1), 1)
  expect_equal(.SOMBetaBinomialTail(1, 10, 0, 1), 0)
  expect_identical(.SOMBetaBinomialTail(1, 10, 0, 1, log_p = TRUE), -Inf)
  expect_equal(.SOMBetaBinomialTail(10, 10, 1, 0), 1)
  expect_equal(.SOMBetaBinomialTail(11, 10, 1, 0), 0)
})

test_that("unusual-share prediction accounts for reference uncertainty", {
  Width <- function(n, m) {
    chance <- .SOMChanceRate(.05, n)
    df_Range <- .SOMSizeMatchedBenchmark(seq_len(n), rep(1L, n), rep(1L, n),
      m, chance, resamples = 4000L, group_screen_alpha = .05)
    old <- diff(stats::qbinom(c(.025, .975), m, chance)) / m
    c(new = df_Range$NoShiftHigh[3] - df_Range$NoShiftLow[3], old = old)
  }
  same <- Width(100, 100)
  larger <- Width(100, 300)
  small <- Width(1000, 2)
  expect_gt(same["new"], same["old"])
  expect_gt(larger["new"], larger["old"])
  expect_equal(unname(small["new"]), unname(small["old"]))
  zero <- .SOMSizeMatchedBenchmark(1:6, rep(1L, 6), rep(1L, 6), 20L, 0,
    group_screen_alpha = .01)
  expect_identical(unlist(zero[3, ], use.names = FALSE), rep(0, 3))
})

test_that("other benchmark effects retain the round-2 draws", {
  df_Ranges <- .SOMSizeMatchedBenchmark(c(1, 2, 2, 4, 5, 6),
    c(1L, 1L, 2L, 2L, 3L, 3L), c(1L, 1L, 1L, 2L, 2L, 2L),
    8L, 1 / 7, resamples = 100L, seed = 55L)
  # Replay the original draws on this R build. Compute the distance effects
  # independently from expanded samples, including half credit for ties.
  set.seed(55L)
  distance <- c(1, 2, 2, 4, 5, 6)
  draws <- replicate(100L, {
    a <- rep(distance, stats::rmultinom(1L, 6, rep(1 / 6, 6))[, 1L])
    b <- rep(distance, stats::rmultinom(1L, 8, rep(1 / 6, 6))[, 1L])
    invisible(stats::rbinom(1L, 8, 1 / 7))
    c(mean(outer(b, a, ">")) + 0.5 * mean(outer(b, a, "==")),
      max(abs(stats::ecdf(a)(distance) - stats::ecdf(b)(distance))))
  })
  expected <- rbind(
    stats::quantile(draws[1, ], c(.025, .975, .5), names = FALSE),
    c(0, stats::quantile(draws[2, ], c(.95, .5), names = FALSE)),
    c(0, .355057694142218, .105797672122509),
    c(0, .166232796473502, .0207208396239082)
  )
  expect_equal(unname(as.matrix(df_Ranges[c(1, 2, 4, 5), ])), expected, tolerance = 1e-14)
  set.seed(912)
  before <- .Random.seed
  invisible(.SOMSizeMatchedBenchmark(1:6, rep(1L, 6), rep(1L, 6), 20L, 0,
    group_screen_alpha = .01))
  expect_identical(.Random.seed, before)
})

test_that("cohort and group excess share the predictive tail including rank zero", {
  model <- ProjectionTestModel()
  df_Projection <- EmbeddedTestData("Projection")[1:12, , drop = FALSE]
  result <- suppressMessages(suppressWarnings(Cluster_Project(model, df_Projection,
    benchmark_resamples = 10L)))
  overall <- result$ProjectionFit$groups$overall_excess
  shift <- result$ProjectionFit$cohort_shift
  expect_identical(overall$P, shift$P[3])
  expect_true(is.na(shift$WithinNoShift[5]))
  expect_false(anyNA(shift$WithinNoShift[1:4]))
  tests <- result$ProjectionFit$groups$neighbourhood_tests
  chance <- .SOMChanceRate(.05, sum(is.finite(model$DataWithClusters$SOM_Distance_CrossFit)))
  expected <- vapply(seq_len(nrow(tests)), function(i) .SOMBetaBinomialTail(
    tests$UnusualN[i], tests$ProjectedN[i], tests$TrainingUnusualN[i] + 10 * chance,
    tests$TrainingN[i] - tests$TrainingUnusualN[i] + 10 * (1 - chance)), numeric(1))
  expect_equal(tests$P, expected)
  expect_identical(tests$HolmP, stats::p.adjust(tests$P, "holm"))
  expect_equal(tests$ExpectedN, tests$TrainingUnusualRate * tests$ProjectedN)
  for (observed in 0:1) {
    df_Shift <- .SOMCohortShift(1:6, 7, if (observed) 0 else 1, .01,
      rep(1L, 6), 1L, 1L, rep(1L, 6), 1L)
    expect_equal(df_Shift$P[3], 1 - observed)
    df_Individual <- result$DataWithClusters[1, ]
    df_Individual$Flag_Unusual <- as.logical(observed)
    df_Training <- model$DataWithClusters[1:6, ]
    df_Training$Flag_Unusual <- FALSE
    df_Groups <- .SOMNoveltyGroups(df_Individual,
      as.matrix(model$ZScoreObject$ZScores)[1, , drop = FALSE], 1L,
      model, 10L, df_Training, 0)
    expect_equal(df_Groups$overall_excess$P, 1 - observed)
  }
})
