# Recalculate the help and gallery examples with the local package installed.
library(SciDataReportR)
options(browser = function(...) invisible(NULL), viewer = function(...) invisible(NULL))

CheckPanel <- function(object, df_All, n_tests) {
  df_Results <- object$Results
  p <- object$Unadjusted$plot
  stopifnot(nrow(df_Results) == n_tests, !nrow(object$Unadjusted$Missing),
            !anyDuplicated(df_Results[c("Predictor", "Outcome")]),
            all(is.finite(df_Results$PValue)))
  # Rebuild the entire correction family independently of the matrix results.
  raw <- rep(NA_real_, n_tests)
  for (i in which(df_Results$Outcome == "age")) {
    marker <- df_All[[df_Results$Predictor[i]]]
    keep <- complete.cases(marker, df_All$age)
    test <- stats::cor.test(marker[keep], df_All$age[keep])
    raw[i] <- test$p.value
    stopifnot(sum(keep) == df_Results$N[i],
              abs(abs(test$estimate) - df_Results$Estimate[i]) < 1e-8)
  }
  df_Diagnosis <- subset(df_Results, Predictor == "Ab_42" & Outcome == "Diagnosis")
  model <- stats::lm(Ab_42 ~ Diagnosis, data = df_All)
  p_diagnosis <- stats::anova(model)[["Pr(>F)"]][1]
  stopifnot(nrow(df_Diagnosis) == 1, df_Diagnosis$N == stats::nobs(model),
            abs(p_diagnosis - df_Diagnosis$PValue) < 1e-12,
            round(summary(model)$r.squared, 3) == df_Diagnosis$Estimate)
  for (i in which(df_Results$Test == "ANOVA")) {
    x <- df_All[[df_Results$Outcome[i]]]
    y <- df_All[[df_Results$Predictor[i]]]
    fit <- stats::lm(y ~ x)
    raw[i] <- stats::anova(fit)[["Pr(>F)"]][1]
    stopifnot(stats::nobs(fit) == df_Results$N[i])
  }
  adjusted <- stats::p.adjust(raw, method = "BH")
  stopifnot(all(is.finite(raw)), max(abs(df_Results$PValue - raw)) < 1e-12,
            max(abs(df_Results$PValueFDR - adjusted)) < 1e-12)
  # Align by the data keys before checking symbols, colors and sizes.
  keys <- paste(df_Results$Predictor, df_Results$Outcome)
  idx <- match(paste(p$data$YVar, p$data$XVar), keys)
  stopifnot(!anyNA(idx), !anyDuplicated(idx), length(idx) == length(keys))
  prob <- adjusted[idx]
  bands <- ifelse(prob <= .001, 4, ifelse(prob <= .01, 3, ifelse(prob < .05, 2, 1)))
  built <- ggplot2::ggplot_build(p)
  df_Points <- built$data[[1]]
  scale <- built$plot$scales$get_scales("colour")
  stopifnot(all(df_Points$shape == c(16,17,15,18)[bands]),
            all(df_Points$size == c(2,3.5,4,6)[bands]),
            all(df_Points$colour == scale$map(scale$transform(abs(df_Results$Estimate[idx])))))
  message(n_tests, " comparisons. Amyloid beta 42 by diagnosis, N = ", df_Diagnosis$N,
          ", raw p = ", df_Diagnosis$PValue, ", BH p = ", df_Diagnosis$PValueFDR)
}

CheckGenotypes <- function(screen, df_Genotypes, n_tests) {
  df_Cells <- dplyr::bind_rows(screen$Plots$Continuous$data, screen$Plots$Categorical$data)
  group <- stats::relevel(droplevels(df_Genotypes$Genotype), "E3E3")
  stopifnot(nrow(df_Cells) == n_tests, !length(screen$Warnings),
            identical(as.integer(table(group)), c(167L, 37L, 8L, 106L, 13L)),
            !anyDuplicated(df_Cells[c("Variable", "Group")]))
  raw <- numeric(n_tests)
  for (i in seq_len(n_tests)) {
    y <- df_Genotypes[[df_Cells$Variable[i]]]
    ref <- stats::na.omit(y[group == "E3E3"])
    if (df_Cells$Type[i] == "Categorical") {
      keep <- group %in% c("E3E3", df_Cells$Group[i])
      counts <- table(droplevels(group[keep]), y[keep])
      test <- suppressWarnings(stats::chisq.test(counts, correct = TRUE))
      raw[i] <- if (any(test$expected < 5)) stats::fisher.test(counts)$p.value else test$p.value
      stopifnot(abs(df_Cells$MinExpected[i] - min(test$expected)) < 1e-10)
      v <- sqrt(sum((counts - test$expected)^2 / test$expected) / sum(counts))
      stopifnot(df_Cells$NReferent[i] == sum(counts["E3E3", ]),
                df_Cells$NGroup[i] == sum(counts[df_Cells$Group[i], ]),
                abs(df_Cells$EffectMagnitude[i] - v) < 1e-10)
      next
    }
    estimates <- summary(stats::lm(y ~ group))$coefficients
    contrast <- paste0("group", df_Cells$Group[i])
    difference <- estimates[contrast, 1] / stats::sd(ref)
    raw[i] <- estimates[contrast, 4]
    stopifnot(df_Cells$NReferent[i] == length(ref),
              df_Cells$NGroup[i] == sum(group == df_Cells$Group[i] & !is.na(y)),
              df_Cells$VariableLabel[i] == attr(y, "label"),
              abs(df_Cells$SignedEstimatedMeanDifference[i] - difference) < 1e-10,
              abs(df_Cells$EffectMagnitude[i] - abs(difference)) < 1e-10)
  }
  adjusted <- stats::p.adjust(raw, "BH")
  labels <- ifelse(adjusted <= .001, "***", ifelse(adjusted <= .01, "**",
    ifelse(adjusted < .05, "*", "")))
  stopifnot(max(abs(raw - df_Cells$PValue)) < 1e-10,
            max(abs(adjusted - df_Cells$AdjustedPValue)) < 1e-10,
            all(df_Cells$SignificanceLabel == labels))
  message(n_tests, " APOE comparisons, ", sum(adjusted < .05), " with BH p < 0.05")
}

RunExamples <- function() {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  help <- capture.output(tools::Rd2ex("man/PlotMiningMatrix.Rd"))
  eval(parse(text = help))
  CheckPanel(screen, df_All, 24L)
  source("pkgdown/assets/gallery/PlotMiningMatrix.R", local = TRUE)
  CheckPanel(MiningObj, df_All, 48L)
  article <- readLines("vignettes/PlotMiningMatrix.qmd")
  fences <- grep("^```", article)
  code <- unlist(lapply(seq(1, length(fences), 2), function(i) {
    article[(fences[i] + 1):(fences[i + 1] - 1)]
  }))
  gallery <- MiningObj$Results
  invisible(eval(parse(text = code)))
  stopifnot(isTRUE(all.equal(gallery, MiningObj$Results)),
            isTRUE(all.equal(screen$Results, MiningSubset$Results)))
  eval(parse(text = capture.output(tools::Rd2ex("man/PlotPairwiseMiningMatrix.Rd"))))
  CheckGenotypes(screen, df_Genotypes, 20L)
  source("pkgdown/assets/gallery/PlotPairwiseMiningMatrix.R", local = TRUE)
  CheckGenotypes(screen, df_Genotypes, 60L)
  source("pkgdown/assets/gallery/MakePairwiseHeatmap.R", local = TRUE)
  df_Tests <- heatmap$Results
  stopifnot(nrow(df_Tests) == 52L, all(df_Tests$Referent == "E3E3"),
            identical(unique(df_Tests$Group), c("E2E3", "E2E4", "E3E4", "E4E4")))
  raw <- numeric(nrow(df_Tests))
  for (i in seq_len(nrow(df_Tests))) {
    marker <- df_Genotypes[[df_Tests$Variable[i]]]
    ref <- na.omit(marker[df_Genotypes$Genotype == "E3E3"])
    other <- na.omit(marker[df_Genotypes$Genotype == df_Tests$Group[i]])
    raw[i] <- t.test(other, ref)$p.value
    stopifnot(abs(df_Tests$Estimate[i] - (mean(other) - mean(ref)) / sd(ref)) < 1e-10)
  }
  stopifnot(max(abs(df_Tests$PValue - raw)) < 1e-10,
            max(abs(df_Tests$AdjustedPValue - p.adjust(raw, "BH"))) < 1e-10)
}
RunExamples()
