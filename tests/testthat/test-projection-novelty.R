test_that("conformal novelty p-values match their definition", {
  reference <- c(1, 2, 3, 4)
  expect_equal(.SOMConformalP(c(0, 2, 2.5, 5, NA), reference), c(5, 4, 3, 1, NA) / 5)
  expect_equal(.SOMTrainingConformalP(c(1, 2, 3, 4)), c(4, 3, 2, 1) / 4)
  columns <- .SOMNoveltyColumns(c(.001, .2, .9, NA), outlier_alpha = .01, group_screen_alpha = .05)
  expect_equal(columns$NoveltyQ[1:3], stats::p.adjust(c(.001, .2, .9), "BH"))
  expect_identical(columns$Flag_Outlier, c(TRUE, FALSE, FALSE, NA))
  expect_identical(columns$Flag_Unusual, c(TRUE, FALSE, FALSE, NA))
})

test_that("fit classes give group membership and outliers precedence over membership", {
  fit <- .SOMFitClass(c(TRUE, TRUE, TRUE, TRUE, FALSE), c(FALSE, FALSE, TRUE, TRUE, NA),
    c(FALSE, FALSE, FALSE, TRUE, NA), boundary = c(FALSE, TRUE, FALSE, FALSE, NA))
  expect_identical(as.character(fit), c("Good fit", "Uncertain membership", "Outlier",
    "Member of candidate new group", "Not mapped (incomplete data)"))
  expect_identical(levels(.SOMFitClass(TRUE, FALSE)), .SOMFitClassLevels)
})

test_that("training people carry novelty columns on the projection scale", {
  model <- ProjectionTestModel()
  df_Individual <- model$DataWithClusters
  expect_true(all(c("NoveltyP", "MembershipProbability",
    "FitClass") %in% names(df_Individual)))
  expect_false("NoveltyQ" %in% names(df_Individual))
  expect_equal(df_Individual$NoveltyP, .SOMTrainingConformalP(df_Individual$SOM_Distance_CrossFit))
  expect_setequal(levels(df_Individual$FitClass), SciDataReportR:::.SOMFitClassLevels)
  expect_null(model$ModelInfo_SOM$ProjectionReference$calibration)
})

test_that("the embedded projection cohort gives few outliers and no group or excess", {
  model <- ProjectionTestModel()
  result <- suppressWarnings(suppressMessages(Cluster_Project(model, EmbeddedTestData("Projection"))))
  df_Individual <- result$DataWithClusters
  expect_identical(df_Individual$Flag_Outlier, df_Individual$NoveltyP <= result$Specification$projection$distance_fit$outlier_cutoff)
  expect_lte(mean(df_Individual$Flag_Outlier), .02)
  expect_true(all(df_Individual$Flag_Unusual[df_Individual$Flag_Outlier]))
  expect_false(any(result$ProjectionFit$groups$groups$Candidate))
  expect_false(result$ProjectionFit$groups$overall_excess$Excess)
  expect_identical(levels(df_Individual$FitClass), .SOMFitClassLevels)
  expect_identical(result$DataWithClusters$FitClass, df_Individual$FitClass)
  expect_false(any(c("Projection_Fit_Class", "FitClass_Legacy", "Flag_FarFromMap") %in%
    names(result$DataWithClusters)))
  shift <- result$ProjectionFit$cohort_shift
  expect_identical(shift$Test, c("Distance shift", "Distance distribution",
    "Excess share below group-screen alpha", "Node occupancy", "Cluster prevalence", "Marker structure"))
  expect_gt(shift$P[shift$Test == "Node occupancy"], .05)
  prevalence <- shift[shift$Test == "Cluster prevalence", ]
  expect_identical(prevalence$P, NA_real_)
  expect_true(all(is.finite(unlist(prevalence[c("EffectSize", "NoShiftLow",
    "NoShiftHigh", "NoShiftMedian", "Statistic")], use.names = FALSE))))
  expect_true(is.na(prevalence$WithinNoShift))
  expect_s3_class(result$ProjectionFit$plots$novelty_p_hist, "ggplot")
})

test_that("changed cluster proportions remain descriptive without a P value", {
  ClusterShift <- function(projected_clusters) {
    .SOMCohortShift(1:40, 1:40, rep(.5, 40), .05,
      rep(1:2, 20), rep(1:2, 20), 2L, rep(1:2, each = 20), projected_clusters,
      benchmark = tibble::tibble(NoShiftLow = rep(0, 5),
        NoShiftHigh = rep(1, 5), NoShiftMedian = rep(.1, 5)))
  }
  set.seed(71)
  before <- .Random.seed
  balanced <- ClusterShift(rep(1:2, each = 20))
  changed <- ClusterShift(c(rep(1L, 38), 2L, 2L))
  expect_identical(.Random.seed, before)
  expect_identical(changed$P[5], NA_real_)
  expect_identical(balanced$P[5], NA_real_)
  expect_gt(changed$EffectSize[5], balanced$EffectSize[5])
  expect_gt(changed$Statistic[5], balanced$Statistic[5])
  expect_identical(changed[1:4, ], balanced[1:4, ])
  expect_type(changed$P, "double")
  expect_identical(changed$Test, balanced$Test)
  expect_match(changed$Question[5], "No valid P value")
  expect_output(print(changed, width = Inf), "NA")
  expect_equal(sum(is.na(changed$P)), 1L)
  expect_true(all(is.finite(changed$P[1:4])))
  expect_true(all(is.finite(unlist(changed[5, c("EffectSize", "NoShiftLow",
    "NoShiftHigh", "NoShiftMedian", "Statistic")], use.names = FALSE))))
  rm(".Random.seed", envir = globalenv())
  expect_identical(ClusterShift(rep(1:2, each = 20)), balanced)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("a planted extra cluster is found as a group and as outliers across seeds", {
  model <- ProjectionTestModel()
  vars_Features <- model$vars_used
  df_Training <- EmbeddedTestData(variables = c(vars_Features, "TruthCluster"))
  df_Projection <- EmbeddedTestData("Projection")
  mean_profile <- colMeans(df_Training[df_Training$TruthCluster == levels(df_Training$TruthCluster)[1], vars_Features])
  sd_profile <- vapply(df_Training[vars_Features], stats::sd, numeric(1))
  performance <- vapply(1:5, function(seed) {
    set.seed(seed)
    df_Mixed <- df_Projection[sample(nrow(df_Projection), 130), vars_Features]
    for (variable in vars_Features) {
      df_Mixed[101:130, variable] <- mean_profile[[variable]] + 1.5 * sd_profile[[variable]] +
        rnorm(30, sd = .1 * sd_profile[[variable]])
    }
    result <- suppressWarnings(suppressMessages(Cluster_Project(model, df_Mixed)))
    groups <- result$ProjectionFit$groups$groups
    members <- unique(unlist(groups$Members[groups$Candidate]))
    df_Individual <- result$DataWithClusters
    expect_true(all(groups$NScreens[groups$Candidate] >= 2L))
    expect_identical(df_Individual$Flag_NewGroupMember, df_Individual$.row_id %in% members)
    c(found = any(groups$Candidate), sensitivity = mean(101:130 %in% members),
      false_inclusion = mean(1:100 %in% members),
      planted_outlier = mean(df_Individual$Flag_Outlier[101:130]),
      shift_p = result$ProjectionFit$cohort_shift$P[1])
  }, numeric(5))
  expect_gt(mean(performance["found", ]), .8)
  expect_gt(mean(performance["sensitivity", ]), .8)
  expect_lt(mean(performance["false_inclusion", ]), .10)
  expect_gt(mean(performance["planted_outlier", ]), .8)
  expect_true(all(performance["shift_p", ] < .05))
})


test_that("an extreme person's outlier flag is independent of cohort size", {
  model <- ProjectionTestModel()
  df_Projection <- EmbeddedTestData("Projection")
  df_Extreme <- df_Projection[1, , drop = FALSE]
  df_Extreme[] <- lapply(df_Extreme, function(x) x + 100)
  alone <- suppressMessages(suppressWarnings(Cluster_Project(model, df_Extreme)))
  together <- suppressMessages(suppressWarnings(Cluster_Project(model, rbind(df_Extreme, df_Projection))))
  one <- alone$DataWithClusters
  many <- together$DataWithClusters
  expect_true(one$Flag_Outlier)
  expect_true(one$Flag_BeyondTraining)
  expect_identical(one$Flag_Outlier, many$Flag_Outlier[1])
  expect_identical(one$NoveltyP, many$NoveltyP[1])
  expect_true(all(many$Flag_Unusual[many$Flag_Outlier]))
  expect_equal(many$NoveltyQ, stats::p.adjust(many$NoveltyP, "BH"))
  expect_error(Cluster_Project(model, df_Projection, novelty_alpha = .1,
    group_screen_alpha = .05), "use unusual_alpha and outlier_alpha")
  expect_error(Cluster_Project(model, df_Projection, novelty_fdr = .1), "novelty_fdr")
  expect_error(CreateClusterModel_SOM_MClust(EmbeddedTestData(), novelty_fdr = .1), "novelty_fdr")
  expect_error(CreateClusterModel_SOM_MClust(EmbeddedTestData(), novelty_alpha = .1),
    "unused argument")
})


test_that("neighbourhood merging requires adjacent significant centres", {
  model <- ProjectionTestModel()
  adjacent <- .SOMGridAdjacency(model$ModelInfo_SOM$som_grid$pts)
  neighbourhoods <- lapply(seq_len(nrow(adjacent)), function(i) which(adjacent[i, ]))
  pairs <- which(!adjacent & upper.tri(adjacent), arr.ind = TRUE)
  shared <- vapply(seq_len(nrow(pairs)), function(i)
    length(intersect(neighbourhoods[[pairs[i, 1]]], neighbourhoods[[pairs[i, 2]]])) > 0L,
    logical(1))
  separated <- pairs[which(shared)[1], ]
  expect_length(.SOMMergeNeighbourhoods(separated, neighbourhoods, adjacent), 2L)
  touching <- which(adjacent & upper.tri(adjacent), arr.ind = TRUE)[1, ]
  expect_length(.SOMMergeNeighbourhoods(touching, neighbourhoods, adjacent), 1L)
})

test_that("broad planted groups are candidates and screening sensitivity needs no refits", {
  model <- ProjectionTestModel()
  df_Projection <- EmbeddedTestData("Projection")
  df_Planted <- df_Projection[1:40, , drop = FALSE]
  planted <- scale(as.matrix(df_Planted))
  training_sd <- vapply(EmbeddedTestData(), stats::sd, numeric(1))
  planted <- sweep(planted, 2, 3 * training_sd, "*")
  planted <- sweep(planted, 2, colMeans(EmbeddedTestData()) + 20 * training_sd, "+")
  df_Planted[] <- as.data.frame(planted)
  df_Mixed <- rbind(df_Projection, df_Planted)
  df_Mixed$.row_id <- paste0("person_", seq_len(nrow(df_Mixed)))
  result <- suppressMessages(suppressWarnings(Cluster_Project(model, df_Mixed)))
  groups <- result$ProjectionFit$groups$groups
  expect_true(any(groups$Candidate))
  training_unusual <- model$DataWithClusters$NoveltyP <= .05
  pool <- as.matrix(model$ZScoreObject$ZScores)[training_unusual, , drop = FALSE]
  expect_gt(max(groups$Spread[groups$Candidate]), .SOMMeanPairwiseDistance(pool))
  expect_false(any(c("CoherenceP", "ReferenceSpread") %in% names(groups)))
  sensitivity <- result$ProjectionFit$groups$screen_sensitivity
  expect_equal(sensitivity$GroupScreenAlpha, c(.01, .05, .10))
  expect_named(sensitivity, c("GroupScreenAlpha", "CandidateN", "MemberN", "Members",
    "RecurringCandidateN", "RecurringMemberN", "RecurringMembers"))
  expect_true(all(vapply(sensitivity[c("Members", "RecurringMembers")], is.list, logical(1))))
  expect_true(all(is.finite(sensitivity$CandidateN)))
  expect_true(all(is.finite(sensitivity$RecurringCandidateN)))
  current <- sensitivity$GroupScreenAlpha == .05
  expect_equal(sensitivity$RecurringCandidateN[current], sum(groups$Candidate))
  expect_equal(sensitivity$RecurringMemberN[current], length(unique(unlist(groups$Members[groups$Candidate]))))
  expect_setequal(sensitivity$RecurringMembers[[which(current)]], unlist(groups$Members[groups$Candidate]))
  strict <- suppressMessages(suppressWarnings(Cluster_Project(model, df_Projection,
    unusual_alpha = .02)))
  expect_equal(strict$ProjectionFit$groups$screen_sensitivity$GroupScreenAlpha, c(.01, .05, .10))
  expect_error(Cluster_Project(model, df_Projection, novelty_permutations = 19L),
    "novelty_permutations")
  expect_identical(formals(Cluster_Project.Pipeline_SOM_MClust)$novel_group_min_n, 10L)
})
