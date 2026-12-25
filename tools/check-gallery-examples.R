# Run from the package root with the current SciDataReportR installed.
library(SciDataReportR)

CheckExamples <- function() {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  LoadExample <- function(name) {
    source(file.path("pkgdown/assets/gallery", paste0(name, ".R")), local = parent.frame())$value
  }
  missing_plot <- LoadExample("PlotMissingData")
  stopifnot(inherits(missing_plot$facet, "FacetNull"),
            length(vars_Biomarkers) == 127L, sum(has_missing) == 13L,
            nrow(missing_plot$data) == nrow(df_All) * sum(has_missing))
  LoadExample("PlotVolcanoEffects")
  LoadExample("PlotZScore")
  LoadExample("PlotBetaProfile")
  df_Z <- p_Zscore$data
  df_Beta <- beta_profile$Results
  df_Volcano <- volcano$RawPPlot$data
  stopifnot(length(vars_Biomarkers) == 127L, !anyDuplicated(vars_Biomarkers),
            identical(unique(as.character(df_Z$variable)), vars_Biomarkers),
            identical(df_Beta$Variable, vars_Biomarkers),
            length(unique(df_Z$Category)) == 19L,
            identical(df_Beta$Category, df_Z$Category[match(vars_Biomarkers, df_Z$variable)]),
            nrow(df_Z) == 254L, !anyDuplicated(df_Volcano$Variable),
            setequal(df_Volcano$Variable, vars_Biomarkers),
            identical(levels(df_All$Diagnosis), c("Control", "Impaired")))
  for (variable in vars_Biomarkers) {
    marker <- df_All[[variable]]
    df_Row <- subset(df_Volcano, Variable == variable)
    fit <- lm(marker ~ df_All$Diagnosis)
    p <- summary(fit)$coefficients[2, 4]
    stopifnot(df_Row$N == nobs(fit),
              abs(df_Row$Effect - coef(fit)[2] / sd(marker, na.rm = TRUE)) < 1e-10,
              abs(df_Row$PlotY + log10(p)) < 1e-9,
              abs(df_Row$PValue - p) < 1e-10)
    keep <- complete.cases(marker, df_All$age, df_All$sex)
    model <- lm(scale(df_All$age[keep]) ~ scale(marker[keep]) + df_All$sex[keep])
    df_Age <- subset(df_Beta, Variable == variable)
    stopifnot(df_Age$N == sum(keep), abs(df_Age$Beta - coef(model)[2]) < 1e-10,
              abs(df_Age$PValue - summary(model)$coefficients[2, 4]) < 1e-9)
    for (group in levels(df_All$Diagnosis)) {
      z <- na.omit(as.numeric(scale(marker))[df_All$Diagnosis == group])
      df_Mean <- df_Z[df_Z$variable == variable & df_Z$Group == group, ]
      stopifnot(nrow(df_Mean) == 1L, df_Mean$n == length(z),
                abs(df_Mean$mean - mean(z)) < 1e-10,
                abs(df_Mean$stderror - sd(z) / sqrt(length(z))) < 1e-10)
    }
  }
  significant <- p.adjust(df_Volcano$PValue, "BH") < 0.05
  stopifnot(all(df_Volcano$PlotColor == ifelse(significant,
    ifelse(df_Volcano$Effect > 0, "FDR positive", "FDR negative"), "Not significant")))
  print(table(df_Volcano$PlotColor))
  LoadExample("PlotGroupBoxplot")
  vars_Box <- vars_Selected
  LoadExample("PlotSpiderChart")
  stopifnot(identical(vars_Box, vars_Selected))
  CheckMeans <- function(data, variables, group) {
    difference <- vapply(data[variables], function(x) {
      diff(tapply(as.numeric(scale(x)), group, mean, na.rm = TRUE))
    }, numeric(1))
    print(round(difference, 3))
    stopifnot(sum(abs(difference) < 0.05) == 2L, sum(difference > 0.2) == 2L,
              sum(difference < -0.2) == 2L)
  }
  CheckMeans(df_All, vars_Selected, df_All$Diagnosis)
  LoadExample("PlotGroupHeatmap")
  axis_order <- attr(genotype_plot, "AxisOrder")
  stopifnot(identical(as.integer(table(df_All$Genotype)), c(2L, 37L, 8L, 167L, 106L, 13L)),
            length(vars_Heatmap) == 18L, nrow(genotype_plot$data) == 108L,
            axis_order$cluster_rows, axis_order$cluster_columns)
  means <- vapply(df_All[vars_Heatmap], function(x) {
    as.numeric(tapply(as.numeric(scale(x)), df_All$Genotype, mean, na.rm = TRUE))
  }, numeric(6))
  rownames(means) <- levels(df_All$Genotype)
  colnames(means) <- SampleVariableTypes$Label[match(vars_Heatmap, SampleVariableTypes$Variable)]
  stopifnot(max(abs(genotype_plot$data$Value - as.vector(means))) < 1e-10,
            identical(axis_order$rows, rownames(means)[hclust(dist(means))$order]),
            identical(axis_order$columns, colnames(means)[hclust(dist(t(means)))$order]))
  LoadExample("PlotEmbedding")
  stopifnot(length(vars_Complete) == 114L, nrow(embedding$Scores) == 333L,
            all(is.finite(as.matrix(embedding$Scores))))
  vars_UMAP <- vars_Complete
  LoadExample("PCA_CreateObject-1")
  df_Loadings <- PCA$Lollipop$data
  marker_index <- match(df_Loadings$Variable, SampleVariableTypes$Variable)
  vars_Scores <- PCA$ScoreNames
  loadings <- as.matrix(PCA$LoadingTable[vars_Scores])
  observed <- cor(df_All[PCA$LoadingTable$Variable], PCA$CombinedData[vars_Scores])
  stopifnot(!anyNA(marker_index), !anyDuplicated(SampleVariableTypes$Variable),
            identical(df_Loadings$Category, SampleVariableTypes$MarkerGroup[marker_index]),
            identical(as.character(df_Loadings$PlotLabel), SampleVariableTypes$Label[marker_index]),
            identical(PCA$CombinedData[names(df_All)], df_All),
            setequal(PCA$LoadingTable$Variable, vars_UMAP),
            nrow(PCA$CombinedData) == 333L, length(vars_Scores) == 39L,
            nrow(df_Loadings) == 114L * 39L, all(table(df_Loadings$Variable, df_Loadings$name) == 1L),
            max(abs(observed - loadings)) < 1e-9,
            round(sum(loadings^2) / nrow(loadings), 3) == 0.854)
  # Reproduce the comparison of rotations and the clinical follow-up in Getting started.
  unrotated <- PCA_CreateObject(df_All, variables = vars_Complete, rotate = "none")
  original <- as.matrix(unrotated$LoadingTable[unrotated$ScoreNames])
  stopifnot(sum(complete.cases(df_All[vars_Biomarkers])) == 2L,
            round(PCA$p_scree$data[["Cumulative Var"]][2], 3) == 0.405,
            abs(sum(original^2) - sum(loadings^2)) < 1e-9,
            sum(rowSums(abs(original) >= 0.4) > 1) == 42L,
            sum(rowSums(abs(loadings) >= 0.4) > 1) == 26L)
  df_Scored <- PCA$CombinedData
  component_tests <- PlotMiningMatrix(df_Scored, predictor_vars = vars_Scores,
    outcome_vars = c("Diagnosis", "age", "sex"), fdr_scope = "matrix", PVar = "PValueFDR")
  df_Tests <- component_tests$Results
  df_Group <- subset(df_Tests, Outcome == "Diagnosis")
  stopifnot(nrow(df_Tests) == 117L,
            max(abs(df_Tests$PValueFDR - p.adjust(df_Tests$PValue, "BH"))) < 1e-8,
            df_Group$Predictor[which.max(df_Group$Estimate)] == "RC15",
            all(round(tapply(df_Scored$RC15, df_Scored$Diagnosis, mean), 2) == c(0.17, -0.46)))
  LoadExample("Anomaly_PlotTrajectories")
  stopifnot(all(df_Flagged$ID == 5), identical(sort(df_Flagged$Day), c(102, 190)),
            setequal(subset(plots[[1]]$data, .Review == "Review record")$Day, df_Flagged$Day))
  LoadExample("RCI_CreateObject")
  stopifnot(nrow(rci$RCIValues) == 69L, all(table(rci$RCIValues$Classification) > 0))
  LoadExample("SummarizeTransitions")
  changes <- lapply(split(df_Visits, df_Visits$ID), function(df_Person) {
    diff(df_Person$Fatigue[order(df_Person$Visit)])
  })
  summary <- transitions$condition_summary
  stopifnot(summary$n_developed_condition == sum(vapply(changes, function(x) any(x == 1), logical(1))),
            summary$n_resolved_condition == sum(vapply(changes, function(x) any(x == -1), logical(1))))
  LoadExample("PlotBlandAltman")
  stopifnot(all(result$Results$N == 79L),
            all(round(result$Results$Estimate, 2) == c(-9.63, -2.02, 5.58)),
            round(cor(df_Methods$DeviceA, df_Methods$DeviceB, use = "complete.obs"), 2) == 0.97)
  LoadExample("PlotPhiHeatmap")
  phi <- cor(vapply(df_Symptoms, as.numeric, numeric(nrow(df_Symptoms))))
  stopifnot(round(phi["Dizziness", "Palpitations"], 2) == 0.38,
            round(phi["Fatigue", "Headache"], 2) == -0.02)
  LoadExample("PlotChiSqCovar")
  counts <- with(df_Study, table(Treatment, Nausea))
  stopifnot(counts["Active", "1"] == 86, counts["Placebo", "1"] == 34)
  crp_plot <- LoadExample("PlotInteractionEffectsContinuous")
  LoadExample("PlotSigInteractions")
  stopifnot(nrow(df_Interactions) == 127L, length(plots) == 9L,
            identical(df_Interactions$Outcome[1], "C_Reactive_Protein"),
            setequal(names(plots), paste0(df_Review$Outcome, "__age")),
            length(PlotSigInteractions(df_All, fit, PVar = "PValueFDR")) == 0L)
  p <- vapply(df_Interactions$Outcome, function(marker) {
    model <- lm(df_All[[marker]] ~ age * sex, data = df_All)
    unname(summary(model)$coefficients["age:sexMale", 4])
  }, numeric(1))
  stopifnot(max(abs(df_Interactions$PValue - p)) < 1e-10,
            max(abs(df_Interactions$PValueFDR - p.adjust(p, "BH"))) < 1e-10)
  for (marker in c("C_Reactive_Protein", "IL_5")) {
    plot <- if (marker == "IL_5") plots[["IL_5__age"]] else crp_plot
    keep <- complete.cases(df_All[c("age", "sex", marker)])
    stopifnot(identical(as.numeric(plot$data$predictor), as.numeric(df_All$age[keep])),
              identical(as.numeric(plot$data$outcome), as.numeric(df_All[[marker]][keep])),
              length(strsplit(plot$labels$caption, "\n", fixed = TRUE)[[1]]) == 2L,
              grepl("Slope difference (Male - Female)", plot$labels$caption, fixed = TRUE),
              grepl("FDR p = 0.508", plot$labels$caption, fixed = TRUE))
  }
  LoadExample("Biomarker_EvaluatePerformance")
  expected <- which(complete.cases(df_All[c(vars_Biomarkers, "Diagnosis", "age")]))
  stopifnot(length(expected) == 156L, identical(rows, expected),
            Amyloid42Result$RawBiomarkerThreshold$Direction == "<=")
  for (marker in vars_Biomarkers) {
    fit <- BiomarkerScreen$Evaluations[[paste("Diagnosis", marker, sep = " :: ")]]
    model <- glm(Diagnosis ~ age + df_Common[[marker]], data = df_Common, family = binomial())
    auc <- pROC::auc(df_Common$Diagnosis, fitted(model), direction = "<", quiet = TRUE)
    observed <- subset(BiomarkerScreen$PerformanceTable, Biomarker == marker)
    stopifnot(identical(fit$Predictions$Row, expected), observed$N == length(expected),
              abs(observed$AdjustedAUC - as.numeric(auc)) < 1e-10)
  }
  LoadExample("PlotCorrelationsHeatmap")
  vars_Correlation <- vars_Biomarkers
  LoadExample("PlotSplitCorrelationHeatmap")
  stopifnot(identical(vars_Biomarkers, vars_Correlation))
  LoadExample("PlotCorrelationComparisons")
  stopifnot(identical(vars_Biomarkers, vars_Correlation),
            all(abs(differences$Results$DeltaR) <= 0.25, na.rm = TRUE))
  for (i in which(differences$Results$TestAvailable)) {
    cell <- differences$Results[i, ]
    r <- vapply(split(df_All, df_All$sex), function(df_Group) {
      cor(df_Group[[cell$Predictor]], df_Group[[cell$Outcome]], use = "complete.obs")
    }, numeric(1))
    stopifnot(abs(cell$DeltaR - (r["Male"] - r["Female"])) < 1e-10)
  }
  message("Verified biomarker profiles, volcano colors, group means, PCA, simulated examples, UMAP and longitudinal examples.")
}
CheckExamples()
