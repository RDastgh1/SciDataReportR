# SciDataReportR

SciDataReportR is an R package for clinical data analysis and
interactive reporting. It grew out of repeating the same steps across
studies and teaching trainees how to do them. Even a request to change a
label meant tracking down every table and figure where it appeared.

**The pipeline is part of the science.** How a study codes a missed
visit or defines a comparison group can change who gets included in an
analysis. With SciDataReportR, the study team can review labels,
variable types and missing value codes in one Excel file. Update the
codebook, rerun the report from the original data and share the results
with collaborators.

Install SciDataReportR from GitHub

    install.packages("remotes")
    remotes::install_github("RDastgh1/SciDataReportR")

[Jump to the gallery ↓](#visualization-gallery)

## How the codebook affects the analysis

The first report shows an average wait of 54 minutes at Clinic A and 28
minutes at Clinic B. A collaborator reviewing the figure asks about the
999-minute wait.

Mark 999 as missing in the codebook and compare the two clinics again.
Then try editing the other variables.

**Study codebook**Fictional data

↺  Reset

Wait time

Visit type

Age

Fatigue

Label TypeNumeric Categorical Missing codeNone 999 Category

The study team supplied the coding rules for this example. In a real
study, edit the codebook, run
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
on the original data and render the Quarto report again. [See the full
workflow](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.md).

The demo shows results calculated in advance in R with
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md),
a wrapper for Daniel Sjoberg and colleagues’
[gtsummary](https://www.danieldsjoberg.com/gtsummary/). It selects a
test for each variable and can include effect sizes and covariates. [See
which test it
uses](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#test-selection),
including nonparametric options.

## Visualization gallery

Choose a topic or search by function name. Select a figure to enlarge
it. Choose **Show R code** to reproduce a figure. Select an
**Interactive** preview to explore it at full width.

Find a figure

[Exploratory Data Analysis](#exploratory-data-analysis) [Group
Comparisons](#group-comparisons) [Associations and
Correlations](#associations-and-correlations) [Regression and
Interactions](#regression-and-interactions) [Biomarker
Evaluation](#biomarker-evaluation) [Dimension
Reduction](#dimension-reduction) [Longitudinal
Analysis](#longitudinal-analysis) [Combining
Figures](#combining-figures)

### Exploratory Data Analysis

#### Data Missingness

[![Thirteen biomarkers have missing measurements. Requiring all 127 at
once would leave just two of the 333
participants.](gallery/PlotMissingData.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotMissingData.png)

Thirteen biomarkers have missing measurements. Requiring all 127 at once
would leave just two of the 333 participants.

[`PlotMissingData()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMissingData.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html#review-the-data)

Show R code

    library(SciDataReportR)
    library(dplyr)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- SampleVariableTypes %>%
      filter(Category == "Lab Measures") %>%
      arrange(Subcategory, Label) %>%
      pull(Variable)

    stopifnot(!anyDuplicated(vars_Biomarkers),
              all(vars_Biomarkers %in% names(df_All)))
    has_missing <- vapply(df_All[vars_Biomarkers], anyNA, logical(1))
    PlotMissingData(df_All, variables = vars_Biomarkers[has_missing])

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotMissingData.R)

#### Continuous Variable Distributions

[![Density curves, boxplots and individual AXL and adiponectin
measurements by
diagnosis.](gallery/PlotContinuousDistributions.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotContinuousDistributions.png)

Density curves, boxplots and individual AXL and adiponectin measurements
by diagnosis.

[`PlotContinuousDistributions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotContinuousDistributions.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html#review-the-data)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

    PlotContinuousDistributions(
      data = df_All, variables = c("AXL", "Adiponectin"),
      Fill = "Diagnosis", FacetLabelStyle = "label_only"
    )

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotContinuousDistributions.R)

#### Categorical Variable Distributions

[![Stacked bars show the percentage of participants in each sex,
genotype and diagnosis
category.](gallery/PlotCategoricalDistributions.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotCategoricalDistributions.png)

Stacked bars show the percentage of participants in each sex, genotype
and diagnosis category.

[`PlotCategoricalDistributions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCategoricalDistributions.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html#review-the-data)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Clinical <- c("Diagnosis", "Genotype", "sex")
    PlotCategoricalDistributions(df_All, vars_Clinical)
    PlotCategoricalDistributions(df_All, vars_Clinical, Output = "data")

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotCategoricalDistributions.R)

#### Distributional OutliersInteractive

[![Four ferritin values outside the overall IQR limits, highlighted in
red.](gallery/IQROutliers.png)](https://rdastgh1.github.io/SciDataReportR/gallery/IQROutliers.md)

Four ferritin values outside the overall IQR limits, highlighted in red.

[`IQROutliers()`](https://rdastgh1.github.io/SciDataReportR/reference/IQROutliers.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/data-anomalies.html#distributional-outliers)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    # Assign example IDs before filtering or sorting.
    df_All$ParticipantID <- sprintf("P%03d", seq_len(nrow(df_All)))
    Outliers <- IQROutliers(df_All, "Ferritin", id_var = "ParticipantID")
    Outliers$outlierdf
    Outliers$p
    if (interactive() && requireNamespace("plotly", quietly = TRUE)) {
      plotly::ggplotly(Outliers$p, tooltip = "text")
    }

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/IQROutliers.R)

[Back to topics](#visualization-gallery)

### Group Comparisons

#### Z-Scores by DiagnosisInteractive

[![Group means and standard errors for all 127 biomarkers, colored by
subcategory. Blue stars mark raw p \< 0.05 and green stars mark
FDR-adjusted p \<
0.05.](gallery/PlotZScore.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotZScore.md)

Group means and standard errors for all 127 biomarkers, colored by
subcategory. Blue stars mark raw p \< 0.05 and green stars mark
FDR-adjusted p \< 0.05.

[`PlotZScore()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotZScore.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html#biomarker-profiles)

Show R code

    library(SciDataReportR)
    library(dplyr)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- SampleVariableTypes %>%
      filter(Category == "Lab Measures") %>%
      arrange(Subcategory, Label) %>%
      pull(Variable)

    stopifnot(!anyDuplicated(vars_Biomarkers),
              all(vars_Biomarkers %in% names(df_All)))
    p_Zscore <- PlotZScore(
      df_All, TargetVar = "Diagnosis", variables = vars_Biomarkers,
      VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory",
      RemoveXAxisLabels = TRUE, sort = FALSE, SigFDR_YCoord = 1.75
    ) +
      ggplot2::labs(shape = "Diagnosis") +
      ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
    p_Zscore
    ProfileLegend <-
    function (widget)
    {
        shown <- character()
        for (i in seq_along(widget$x$data)) {
            trace <- widget$x$data[[i]]
            if (identical(trace$mode, "lines"))
                trace$hoverinfo <- "skip"
            if (nzchar(trace$name)) {
                category <- sub("^\\((.*),[^,]+\\)$", "\\1", trace$name)
                trace$name <- trace$legendgroup <- category
                trace$showlegend <- identical(trace$mode, "markers") &&
                    !category %in% shown
                if (trace$showlegend)
                    shown <- c(shown, category)
            }
            widget$x$data[[i]] <- trace
        }
        widget$x$layout$xaxis$showticklabels <- FALSE
        widget$x$layout$hovermode <- "closest"
        widget$x$layout$legend <- list(font = list(size = 12))
        widget
    }
    if (interactive()) {
      ProfileLegend(plotly::ggplotly(p_Zscore, tooltip = "text"))
    }

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotZScore.R)

#### Standardized Regression CoefficientsInteractive

[![Associations of 127 biomarkers with age after adjustment for sex.
Bars show 95% confidence
intervals.](gallery/PlotBetaProfile.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotBetaProfile.md)

Associations of 127 biomarkers with age after adjustment for sex. Bars
show 95% confidence intervals.

[`PlotBetaProfile()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotBetaProfile.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html#biomarker-profiles)

Show R code

    library(SciDataReportR)
    library(dplyr)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- SampleVariableTypes %>%
      filter(Category == "Lab Measures") %>%
      arrange(Subcategory, Label) %>%
      pull(Variable)

    stopifnot(!anyDuplicated(vars_Biomarkers),
              all(vars_Biomarkers %in% names(df_All)))
    beta_profile <- PlotBetaProfile(
      df_All, predictor_vars = vars_Biomarkers,
      outcome_var = "age", covariates = "sex",
      VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory",
      Sort = "original", RemoveXAxisLabels = TRUE
    )
    p_Beta <- beta_profile$Plot +
      ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
    p_Beta
    ProfileLegend <-
    function (widget)
    {
        shown <- character()
        for (i in seq_along(widget$x$data)) {
            trace <- widget$x$data[[i]]
            if (identical(trace$mode, "lines"))
                trace$hoverinfo <- "skip"
            if (nzchar(trace$name)) {
                category <- sub("^\\((.*),[^,]+\\)$", "\\1", trace$name)
                trace$name <- trace$legendgroup <- category
                trace$showlegend <- identical(trace$mode, "markers") &&
                    !category %in% shown
                if (trace$showlegend)
                    shown <- c(shown, category)
            }
            widget$x$data[[i]] <- trace
        }
        widget$x$layout$xaxis$showticklabels <- FALSE
        widget$x$layout$hovermode <- "closest"
        widget$x$layout$legend <- list(font = list(size = 12))
        widget
    }
    if (interactive()) {
      ProfileLegend(plotly::ggplotly(p_Beta, tooltip = "text"))
    }

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotBetaProfile.R)

#### Effect Sizes by Biomarker

[![Signed effect sizes for 12 biomarkers comparing the impaired group
with controls. Colors indicate
subcategory.](gallery/Plot2GroupStats.png)](https://rdastgh1.github.io/SciDataReportR/gallery/Plot2GroupStats.png)

Signed effect sizes for 12 biomarkers comparing the impaired group with
controls. Colors indicate subcategory.

[`Plot2GroupStats()`](https://rdastgh1.github.io/SciDataReportR/reference/Plot2GroupStats.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#category-comparisons)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Panel <- c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7",
                    "MCP_1", "Resistin", "IL_6", "IL_8")
    comparison <- MakeComparisonTable(df_All, "Diagnosis", vars_Panel)
    Plot2GroupStats(
      comparison, x_axis = "signed_effect", PVar = "PValueFDR",
      VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory"
    )$plot

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/Plot2GroupStats.R)

#### Volcano Plot by Diagnosis

[![Impaired minus control for all 127 biomarkers. Height shows raw
significance. Color identifies higher and lower values with BH-adjusted
p \<
0.05.](gallery/PlotVolcanoEffects.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotVolcanoEffects.png)

Impaired minus control for all 127 biomarkers. Height shows raw
significance. Color identifies higher and lower values with BH-adjusted
p \< 0.05.

[`PlotVolcanoEffects()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotVolcanoEffects.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#diagnosis-volcano)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Labs <- subset(SampleVariableTypes, Category == "Lab Measures")$Variable
    volcano <- PlotVolcanoEffects(
      data = df_All, predictor_vars = vars_Labs, outcome_var = "Diagnosis",
      outcome_type = "categorical", Format = "directional", PVar = "PValueFDR",
      LabelMode = "top_n", top_n = 4, codebook = SampleVariableTypes
    )
    unique(volcano$ResultsTable[c("Group2Level", "Group1Level")])
    volcano$RawPPlot +
      ggplot2::labs(title = NULL, x = "Impaired minus control (overall SD)",
                    y = "-log10(raw p-value)", colour = "BH-adjusted p < 0.05")

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotVolcanoEffects.R)

#### Adjusted P-Values by Biomarker

[![Adjusted p-values for 12 biomarkers by diagnosis. Points farther to
the right have smaller
p-values.](gallery/PlotPValueComparisons.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotPValueComparisons.png)

Adjusted p-values for 12 biomarkers by diagnosis. Points farther to the
right have smaller p-values.

[`PlotPValueComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPValueComparisons.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#category-comparisons)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Panel <- c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7",
                    "MCP_1", "Resistin", "IL_6", "IL_8")
    comparison <- MakeComparisonTable(df_All, "Diagnosis", vars_Panel)
    PlotPValueComparisons(
      comparison, PVar = "PValueFDR",
      VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory"
    )

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotPValueComparisons.R)

#### Split Violin Plots

[![Mean amyloid beta 42 is lower in the impaired group. Look at how much
the individual values
overlap.](gallery/PlotSplitViolin.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSplitViolin.png)

Mean amyloid beta 42 is lower in the impaired group. Look at how much
the individual values overlap.

[`PlotSplitViolin()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSplitViolin.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#violin)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    PlotSplitViolin(df_All, Var = "Ab_42", group_var = "Diagnosis")

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSplitViolin.R)

#### Biomarker Distributions by Diagnosis

[![Standardized distributions of six biomarkers with higher, lower and
similar group
means.](gallery/PlotGroupBoxplot.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotGroupBoxplot.png)

Standardized distributions of six biomarkers with higher, lower and
similar group means.

[`PlotGroupBoxplot()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotGroupBoxplot.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#group-boxplots)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Selected <- c("tau", "p_tau", "IL_16", "Vitronectin", "Ab_42", "Creatine_Kinase_MB")
    PlotGroupBoxplot(
      df_All, group_var = "Diagnosis", variables = vars_Selected,
      Scale = TRUE, FillTitle = "Biomarker", group_label = "none"
    )

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotGroupBoxplot.R)

#### Biomarker Profiles by Diagnosis

[![Follow the same six biomarkers around the plot. Use the boxplots to
check how much individual values vary around each group
mean.](gallery/PlotSpiderChart.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSpiderChart.png)

Follow the same six biomarkers around the plot. Use the boxplots to
check how much individual values vary around each group mean.

[`PlotSpiderChart()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSpiderChart.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#group-boxplots)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Selected <- c("tau", "p_tau", "IL_16", "Vitronectin", "Ab_42", "Creatine_Kinase_MB")
    PlotSpiderChart(
      df_All, variables = vars_Selected, group_var = "Diagnosis",
      ShowPoints = TRUE, AxisLabelSize = 10
    )

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSpiderChart.R)

#### Mean Z-Scores by APOE Genotype

[![All six genotypes and 18 biomarkers are clustered by similarity. Only
two participants have the E2E2
genotype.](gallery/PlotGroupHeatmap.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotGroupHeatmap.png)

All six genotypes and 18 biomarkers are clustered by similarity. Only
two participants have the E2E2 genotype.

[`PlotGroupHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotGroupHeatmap.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#genotype-means)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Lipoproteins <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
    vars_Heatmap <- c(
      vars_Lipoproteins, "tau", "p_tau", "CgA", "Osteopontin",
      "Ab_42", "Ferritin", "IL_16", "Cortisol"
    )
    df_Heatmap <- df_All
    df_Heatmap[vars_Heatmap] <- lapply(df_Heatmap[vars_Heatmap], function(x) as.numeric(scale(x)))
    group_n <- table(df_Heatmap$Genotype)

    genotype_plot <- PlotGroupHeatmap(
      df_Heatmap, group_var = "Genotype", variables = vars_Heatmap,
      codebook = SampleVariableTypes, value_label = "Mean Z-score",
      cluster_rows = TRUE, cluster_columns = TRUE
    )
    genotype_plot +
      ggplot2::scale_y_discrete(labels = function(x) paste0(x, " (n = ", group_n[x], ")"))

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotGroupHeatmap.R)

#### Biomarker Differences by APOE Genotype

[![Mean differences from E3E3 in reference SD units for 13 biomarkers.
Stars use BH adjustment across 52
comparisons.](gallery/MakePairwiseHeatmap.png)](https://rdastgh1.github.io/SciDataReportR/gallery/MakePairwiseHeatmap.png)

Mean differences from E3E3 in reference SD units for 13 biomarkers.
Stars use BH adjustment across 52 comparisons.

[`MakePairwiseHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/MakePairwiseHeatmap.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#apoe-genotype)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    table(df_All$Genotype, useNA = "ifany")
    df_Genotypes <- dplyr::filter(df_All, Genotype != "E2E2")
    vars_Lipoproteins <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
    vars_Panel <- c(vars_Lipoproteins, "Ab_42", "tau", "p_tau")
    heatmap <- MakePairwiseHeatmap(
      df_Genotypes, group_var = "Genotype", variables = vars_Panel,
      Referent = "E3E3", adjust_method = "fdr", adjust_scope = "matrix"
    )
    heatmap$Plot +
      ggplot2::labs(x = "APOE genotype compared with E3E3") +
      ggplot2::theme(axis.title.x = ggplot2::element_text())

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/MakePairwiseHeatmap.R)

#### Pairwise Comparisons by APOE Genotype

[![Absolute differences for 13 biomarkers and Cramér’s V for diagnosis
and sex relative to E3E3. Stars use BH adjustment across all 60
comparisons.](gallery/PlotPairwiseMiningMatrix.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotPairwiseMiningMatrix.png)

Absolute differences for 13 biomarkers and Cramér’s V for diagnosis and
sex relative to E3E3. Stars use BH adjustment across all 60 comparisons.

[`PlotPairwiseMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPairwiseMiningMatrix.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#genotype-matrix)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    table(df_All$Genotype, useNA = "ifany")
    df_Genotypes <- dplyr::filter(df_All, Genotype != "E2E2")
    vars_Lipoproteins <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
    vars_Panel <- c(vars_Lipoproteins, "Ab_42", "tau", "p_tau")
    table(df_Genotypes$Genotype, df_Genotypes$Diagnosis)
    table(df_Genotypes$Genotype, df_Genotypes$sex)
    screen <- PlotPairwiseMiningMatrix(
      data = df_Genotypes, group_var = "Genotype",
      variables = c(vars_Panel, "Diagnosis", "sex"),
      Referent = "E3E3", adjust_scope = "matrix", star_p = "adjusted"
    )
    patchwork::wrap_plots(
      screen$Plots$Continuous +
        ggplot2::guides(fill = ggplot2::guide_colourbar(title = "Difference\n(E3E3 SD, absolute)")),
      screen$Plots$Categorical +
        ggplot2::guides(fill = ggplot2::guide_colourbar(title = "Cramer's V")),
      ncol = 1, heights = c(3, 1)
    )

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotPairwiseMiningMatrix.R)

#### Agreement Between Measurements

[![The devices correlate at 0.97. The limits of agreement (−9.63 to
5.58) exceed a tolerance of 5
units.](gallery/PlotBlandAltman.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotBlandAltman.png)

The devices correlate at 0.97. The limits of agreement (−9.63 to 5.58)
exceed a tolerance of 5 units.

[`PlotBlandAltman()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotBlandAltman.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#agreement)

Show R code

    library(SciDataReportR)
    set.seed(41)
    # Device B reads about 2 units higher than device A.
    truth <- rnorm(80, mean = 100, sd = 15)
    df_Methods <- data.frame(
      DeviceA = truth + rnorm(80, sd = 3),
      DeviceB = truth + 2 + rnorm(80, sd = 3),
      Site = rep(c("East", "West", NA, "West"), 20)
    )
    df_Methods$DeviceB[1] <- NA
    result <- PlotBlandAltman(df_Methods, "DeviceA", "DeviceB")
    result$plot

    # All 79 pairs contribute, including those with missing site information.
    result$Results[c("Term", "Estimate", "ConfLow", "ConfHigh", "N")]

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotBlandAltman.R)

[Back to topics](#visualization-gallery)

### Associations and Correlations

#### Exploratory Association Matrix

[![Read across amyloid beta 42. The age correlation and the diagnosis
comparison use different numbers of
participants.](gallery/PlotMiningMatrix.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotMiningMatrix.png)

Read across amyloid beta 42. The age correlation and the diagnosis
comparison use different numbers of participants.

[`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/PlotMiningMatrix.html#reading-the-amyloid-row)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- c(
      "Ab_42", "Calbindin", "Cortisol", "Insulin",
      "Adiponectin", "Leptin", "Fibrinogen", "MMP7",
      "MCP_1", "Resistin", "IL_6", "IL_8"
    )
    vars_Clinical <- c("age", "sex", "Diagnosis", "Genotype")
    MiningObj <- PlotMiningMatrix(
      data = df_All, predictor_vars = vars_Biomarkers,
      outcome_vars = vars_Clinical, fdr_scope = "matrix", PVar = "PValueFDR"
    )
    MiningObj$Unadjusted$plot

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotMiningMatrix.R)

#### Correlation Matrix

[![Tau and phosphorylated tau correlate at 0.91 in 233 participants. The
stars account for the other pairs in the
matrix.](gallery/PlotCorrelationsHeatmap.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotCorrelationsHeatmap.png)

Tau and phosphorylated tau correlate at 0.91 in 233 participants. The
stars account for the other pairs in the matrix.

[`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/PlotCorrelationsHeatmap.html#correlations-among-biomarkers)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- c("AXL", "Calbindin", "Ferritin", "Adiponectin",
                         "MMP7", "MMP10", "tau", "p_tau")
    CorrObj <- PlotCorrelationsHeatmap(
      data = df_All,
      predictor_vars = vars_Biomarkers
    )

    CorrObj$FDRCorrected$plot

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotCorrelationsHeatmap.R)

#### Correlations by Sex

[![Compare the two triangles for each biomarker pair. A star in just one
group doesn’t establish a difference between
groups.](gallery/PlotSplitCorrelationHeatmap.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSplitCorrelationHeatmap.png)

Compare the two triangles for each biomarker pair. A star in just one
group doesn’t establish a difference between groups.

[`PlotSplitCorrelationHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSplitCorrelationHeatmap.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/PlotCorrelationsHeatmap.html#split-by-sex)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- c("AXL", "Calbindin", "Ferritin", "Adiponectin",
                         "MMP7", "MMP10", "tau", "p_tau")
    fit <- PlotSplitCorrelationHeatmap(
      data = df_All, predictor_vars = vars_Biomarkers,
      split_var = "sex", split_levels = c("Female", "Male")
    )
    fit$FDRCorrected$plot

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSplitCorrelationHeatmap.R)

#### Differences in Correlations by Sex

[![Each cell tests a difference directly. Positive values mean the
correlation is higher in males than in
females.](gallery/PlotCorrelationComparisons.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotCorrelationComparisons.png)

Each cell tests a difference directly. Positive values mean the
correlation is higher in males than in females.

[`PlotCorrelationComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationComparisons.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/PlotCorrelationsHeatmap.html#sex-differences)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- c("AXL", "Calbindin", "Ferritin", "Adiponectin",
                         "MMP7", "MMP10", "tau", "p_tau")
    differences <- PlotCorrelationComparisons(
      df_All, predictor_vars = vars_Biomarkers, group_var = "sex",
      reference_group = "Female", comparison_group = "Male", triangle = "upper",
      color_limits = c(-0.25, 0.25)
    )
    differences$FDRCorrected$plot

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotCorrelationComparisons.R)

#### Correlation Coefficients and Significance

[![Correlation coefficients and significance symbols in an
eight-biomarker
matrix.](gallery/add_r_and_stars.png)](https://rdastgh1.github.io/SciDataReportR/gallery/add_r_and_stars.png)

Correlation coefficients and significance symbols in an eight-biomarker
matrix.

[`add_r_and_stars()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnnotations.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/PlotCorrelationsHeatmap.html#adding-correlation-coefficients-and-significance-stars)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- c("AXL", "Calbindin", "Ferritin", "Adiponectin",
                         "MMP7", "MMP10", "tau", "p_tau")
    CorrObj <- PlotCorrelationsHeatmap(
      data = df_All,
      predictor_vars = vars_Biomarkers
    )


    add_r_and_stars(
      CorrObj,
      star_from = "fdr"
    )

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/add_r_and_stars.R)

#### Changes in Correlation Coefficients

[![Male minus female correlations with the differences printed in each
cell.](gallery/add_delta_r_and_stars.png)](https://rdastgh1.github.io/SciDataReportR/gallery/add_delta_r_and_stars.png)

Male minus female correlations with the differences printed in each
cell.

[`add_delta_r_and_stars()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnnotations.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/PlotCorrelationsHeatmap.html#sex-differences)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- c("AXL", "Calbindin", "Ferritin", "Adiponectin",
                         "MMP7", "MMP10", "tau", "p_tau")
    differences <- PlotCorrelationComparisons(
      df_All, predictor_vars = vars_Biomarkers, group_var = "sex",
      reference_group = "Female", comparison_group = "Male", triangle = "upper",
      color_limits = c(-0.25, 0.25)
    )
    add_delta_r_and_stars(differences, star_from = "fdr")

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/add_delta_r_and_stars.R)

#### Direction of Associations

[![Heatmaps show positive and negative associations on separate color
scales.](gallery/PlotDirectionalHeatmaps.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotDirectionalHeatmaps.png)

Heatmaps show positive and negative associations on separate color
scales.

[`PlotDirectionalHeatmaps()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotDirectionalHeatmaps.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/associations.html#direction)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    upper <- PlotDirectionalHeatmaps(
      df_All,
      variables = c("Diagnosis", "sex", "age", "AXL", "Adiponectin",
                    "Alpha_1_Antitrypsin", "C_Reactive_Protein", "Cortisol",
                    "Insulin", "Leptin"),
      triangle = "upper"
    )
    upper$FDRCorrected$plot

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotDirectionalHeatmaps.R)

#### Correlations Between Binary Variables

[![Dizziness and palpitations tend to occur together in this simulation.
Fatigue and headache show little
association.](gallery/PlotPhiHeatmap.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotPhiHeatmap.png)

Dizziness and palpitations tend to occur together in this simulation.
Fatigue and headache show little association.

[`PlotPhiHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPhiHeatmap.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/associations.html#symptoms)

Show R code

    library(SciDataReportR)
    set.seed(41)
    severity <- rnorm(180)
    df_Symptoms <- data.frame(
      Fatigue = severity + rnorm(180) > 0,
      Dizziness = severity + rnorm(180) > 0.4,
      Headache = rnorm(180) > 0.5,
      Palpitations = severity + rnorm(180) > 0.8,
      Nausea = rnorm(180) > 1,
      Breathlessness = severity + rnorm(180) > 0.7
    )
    df_Symptoms[] <- lapply(df_Symptoms, factor, levels = c(FALSE, TRUE),
                            labels = c("Absent", "Present"))
    fit <- PlotPhiHeatmap(df_Symptoms, CatVars = names(df_Symptoms), triangle = "upper")
    fit$BinaryMapping
    fit$FDRCorrected$plot

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotPhiHeatmap.R)

#### Point-Biserial Correlations

[![Point-biserial correlations of eight biomarkers with diagnosis and
sex.](gallery/PlotPointCorrelationsHeatmap.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotPointCorrelationsHeatmap.png)

Point-biserial correlations of eight biomarkers with diagnosis and sex.

[`PlotPointCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPointCorrelationsHeatmap.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/associations.html#binary)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    fit <- PlotPointCorrelationsHeatmap(
      data = df_All, CatVars = c("Diagnosis", "sex"),
      ContVars = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                        "Adiponectin", "Leptin", "Fibrinogen", "MMP7"), fdr_scope = "per_predictor"
    )
    fit$BinaryMapping
    fit$FDRCorrected$plot

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotPointCorrelationsHeatmap.R)

#### Covariate-Adjusted Group Differences

[![Age-adjusted biomarker differences by diagnosis and
sex.](gallery/PlotAnovaRelationshipsMatrix.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotAnovaRelationshipsMatrix.png)

Age-adjusted biomarker differences by diagnosis and sex.

[`PlotAnovaRelationshipsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnovaRelationshipsMatrix.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/associations.html#binary)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    fit <- PlotAnovaRelationshipsMatrix(
      data = df_All, CatVars = c("Diagnosis", "sex"),
      ContVars = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                        "Adiponectin", "Leptin", "Fibrinogen", "MMP7"), covariates = "age",
      fdr_scope = "per_outcome"
    )
    fit$FDRCorrected$plot

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotAnovaRelationshipsMatrix.R)

#### Associations Between Categorical Variables

[![Nausea was more common in the simulated active group (86 of 180) than
in the placebo group (34 of
180).](gallery/PlotChiSqCovar.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotChiSqCovar.png)

Nausea was more common in the simulated active group (86 of 180) than in
the placebo group (34 of 180).

[`PlotChiSqCovar()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotChiSqCovar.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/associations.html#symptoms)

Show R code

    library(SciDataReportR)
    set.seed(41)
    df_Study <- data.frame(
      Site = factor(rep(c("East", "West", "North"), each = 120)),
      Treatment = factor(rep(c("Active", "Placebo"), 180))
    )
    df_Study$Fatigue <- factor(rbinom(360, 1, 0.4))
    df_Study$Headache <- factor(rbinom(360, 1, 0.25))
    df_Study$Nausea <- factor(rbinom(360, 1, ifelse(df_Study$Treatment == "Active", 0.5, 0.2)))
    fit <- PlotChiSqCovar(
      data = df_Study, predictor_vars = c("Site", "Treatment"),
      outcome_vars = c("Fatigue", "Headache", "Nausea")
    )
    fit$p_FDR
    with(df_Study, table(Treatment, Nausea))

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotChiSqCovar.R)

#### Category Proportions by Group

[![Percentages within each APOE genotype. The overall Fisher test
compares diagnosis across all
genotypes.](gallery/PlotAssociations.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotAssociations.png)

Percentages within each APOE genotype. The overall Fisher test compares
diagnosis across all genotypes.

[`PlotAssociations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAssociations.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/associations.html#genotype)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    bars <- PlotAssociations(df_All, "Diagnosis", "Genotype")
    bars
    bars$Results[c("Test", "MinExpected", "PValue", "N")]

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotAssociations.R)

#### Individual Biomarker Correlations

[![Tau and phosphorylated tau measurements are positively correlated in
233 participants with both
measurements.](gallery/PlotSigCorrelations.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSigCorrelations.png)

Tau and phosphorylated tau measurements are positively correlated in 233
participants with both measurements.

[`PlotSigCorrelations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSigCorrelations.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/PlotCorrelationsHeatmap.html#investigating-significant-correlations)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    correlations <- PlotCorrelationsHeatmap(
      df_All, predictor_vars = c("tau", "Ab_42"),
      outcome_vars = "p_tau", fdr_scope = "matrix"
    )
    plots <- PlotSigCorrelations(df_All, correlations, PVar = "PValueFDR")
    names(plots)
    if (length(plots)) plots[[1]]

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSigCorrelations.R)

[Back to topics](#visualization-gallery)

### Regression and Interactions

#### Forest Plot of Regression Estimates

[![Read across each row to compare standardized estimates for four
biomarker outcomes. Check which intervals cross
zero.](gallery/PlotForestFromTable.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotForestFromTable.png)

Read across each row to compare standardized estimates for four
biomarker outcomes. Check which intervals cross zero.

[`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/PlotForestFromTable.html#default-forest-plot)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)

    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

    # Several predictors screened against several outcomes
    urt <- MakeUnivariateRegressionTable(
      data = df_All,
      outcome_vars = c("AXL", "tau", "p_tau", "Ferritin"),
      predictor_vars = c("age", "sex", "Adiponectin", "Cortisol", "Insulin"),
      fdr_scope = "matrix"
    )

    PlotForestFromTable(urt)

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotForestFromTable.R)

#### Kaplan-Meier Curves by Sex

[![In the lung cancer study, estimated median survival was 270 days for
men and 426 days for women. The plus signs mark
censoring.](gallery/Survival_Plot.png)](https://rdastgh1.github.io/SciDataReportR/gallery/Survival_Plot.png)

In the lung cancer study, estimated median survival was 270 days for men
and 426 days for women. The plus signs mark censoring.

[`Survival_Plot()`](https://rdastgh1.github.io/SciDataReportR/reference/Survival_Plot.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/survival-analysis.html#survival-by-group)

Show R code

    library(SciDataReportR)
    df_Lung <- survival::lung
    df_Lung$event <- df_Lung$status == 2
    df_Lung$sex <- factor(df_Lung$sex, levels = 1:2, labels = c("Male", "Female"))
    attr(df_Lung$time, "label") <- "Follow-up (days)"
    attr(df_Lung$sex, "label") <- "Sex"
    km <- Survival_Analyze(df_Lung, "time", "event", method = "kaplan_meier",
      group_var = "sex", log_rank = TRUE)
    Survival_Plot(km, show_log_rank = TRUE)

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/Survival_Plot.R)

#### Partial Regression

[![Does AXL vary with age after accounting for adiponectin? Each axis
shows the variation left after adjusting for
adiponectin.](gallery/PlotPartialRegressionScatter.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotPartialRegressionScatter.png)

Does AXL vary with age after accounting for adiponectin? Each axis shows
the variation left after adjusting for adiponectin.

[`PlotPartialRegressionScatter()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPartialRegressionScatter.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeUnivariateRegressionTable.html#partial-regression)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    result <- PlotPartialRegressionScatter(df_All, IndepVar = "age",
      DepVar = "AXL", covariates = "Adiponectin")
    result$plot

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotPartialRegressionScatter.R)

#### Age-by-Sex Interaction Matrix

[![Nine of 127 biomarkers had raw interaction p \< 0.05. None passed FDR
correction. Hatching marks opposite
slopes.](gallery/PlotInteractionEffectsMatrix.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotInteractionEffectsMatrix.png)

Nine of 127 biomarkers had raw interaction p \< 0.05. None passed FDR
correction. Hatching marks opposite slopes.

[`PlotInteractionEffectsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotInteractionEffectsMatrix.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/associations.html#interactions)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Labs <- subset(SampleVariableTypes, Category == "Lab Measures")$Variable
    fit <- PlotInteractionEffectsMatrix(
      df_All, interVar = "sex", fdr_scope = "matrix",
      predictor_vars = "age", outcome_vars = vars_Labs
    )
    df_Interactions <- subset(fit$Results, Term == "Interaction")
    df_Interactions <- df_Interactions[order(df_Interactions$PValue), ]
    df_Review <- subset(df_Interactions, PValue < 0.05)
    df_Review[c("OutcomeLabel", "N", "PValue", "PValueFDR")]
    panel <- PlotInteractionEffectsMatrix(
      df_All, interVar = "sex", predictor_vars = "age", outcome_vars = df_Review$Outcome
    )
    panel$Unadjusted$plot +
      ggplot2::theme(aspect.ratio = 3) +
      ggplot2::labs(caption = "9 of 127 interactions had raw p < 0.05. None passed FDR correction.")

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotInteractionEffectsMatrix.R)

#### C-Reactive Protein and Age by Sex

[![The age slopes point in opposite directions. The interaction did not
pass FDR
correction.](gallery/PlotInteractionEffectsContinuous.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotInteractionEffectsContinuous.png)

The age slopes point in opposite directions. The interaction did not
pass FDR correction.

[`PlotInteractionEffectsContinuous()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotInteractionEffectsContinuous.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/associations.html#slope)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Labs <- subset(SampleVariableTypes, Category == "Lab Measures")$Variable
    fit <- PlotInteractionEffectsMatrix(
      df_All, interVar = "sex", fdr_scope = "matrix",
      predictor_vars = "age", outcome_vars = vars_Labs
    )
    df_Interactions <- subset(fit$Results, Term == "Interaction")
    df_Interactions <- df_Interactions[order(df_Interactions$PValue), ]
    df_Review <- subset(df_Interactions, PValue < 0.05)
    df_Review[c("OutcomeLabel", "N", "PValue", "PValueFDR")]
    PlotInteractionEffectsContinuous(
      df_All, interVar = "sex", outcome_var = "C_Reactive_Protein", predictor_var = "age",
      adjust = FALSE,
      interaction_results = subset(df_Interactions, Outcome == "C_Reactive_Protein")
    )

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotInteractionEffectsContinuous.R)

#### Interleukin 5 and Age by Sex

[![The age-by-sex interaction did not pass FDR
correction.](gallery/PlotSigInteractions.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSigInteractions.png)

The age-by-sex interaction did not pass FDR correction.

[`PlotSigInteractions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSigInteractions.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/associations.html#significant)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Labs <- subset(SampleVariableTypes, Category == "Lab Measures")$Variable
    fit <- PlotInteractionEffectsMatrix(
      df_All, interVar = "sex", fdr_scope = "matrix",
      predictor_vars = "age", outcome_vars = vars_Labs
    )
    df_Interactions <- subset(fit$Results, Term == "Interaction")
    df_Interactions <- df_Interactions[order(df_Interactions$PValue), ]
    df_Review <- subset(df_Interactions, PValue < 0.05)
    df_Review[c("OutcomeLabel", "N", "PValue", "PValueFDR")]
    plots <- PlotSigInteractions(df_All, fit, PVar = "PValue", adjust = FALSE, standardize = FALSE)
    names(plots)
    plots[["IL_5__age"]]

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSigInteractions.R)

[Back to topics](#visualization-gallery)

### Biomarker Evaluation

#### ROC Curve for a Single Biomarker

[![ROC curves for amyloid beta 42, the covariate model and the combined
model.](gallery/Biomarker_EvaluatePerformance.png)](https://rdastgh1.github.io/SciDataReportR/gallery/Biomarker_EvaluatePerformance.png)

ROC curves for amyloid beta 42, the covariate model and the combined
model.

[`Biomarker_EvaluatePerformance()`](https://rdastgh1.github.io/SciDataReportR/reference/Biomarker_EvaluatePerformance.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/BiomarkerPerformance.html#amyloid-beta-42-as-a-candidate-biomarker)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- c("Ab_42", "tau", "p_tau", "Serum_Amyloid_P", "AXL")
    BiomarkerScreen <- Biomarker_ScreenPerformance(
      data = df_All, outcome_vars = "Diagnosis", biomarker_vars = vars_Biomarkers,
      covariates = "age", positive_level = "Impaired",
      AnalysisSample = "common", codebook = SampleVariableTypes
    )
    rows <- BiomarkerScreen$Evaluations[["Diagnosis :: Ab_42"]]$Predictions$Row
    df_Common <- df_All[rows, ]
    Amyloid42Result <- Biomarker_EvaluatePerformance(
      data = df_Common, outcome_var = "Diagnosis", biomarker_var = "Ab_42",
      covariates = "age", positive_level = "Impaired", raw_direction = "lower",
      codebook = SampleVariableTypes
    )
    Amyloid42Result$Plots$ROC

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/Biomarker_EvaluatePerformance.R)

#### Change in AUC by Biomarker

[![Change in AUC when each biomarker is added to the age model for the
same 156
participants.](gallery/Biomarker_ScreenPerformance.png)](https://rdastgh1.github.io/SciDataReportR/gallery/Biomarker_ScreenPerformance.png)

Change in AUC when each biomarker is added to the age model for the same
156 participants.

[`Biomarker_ScreenPerformance()`](https://rdastgh1.github.io/SciDataReportR/reference/Biomarker_ScreenPerformance.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/BiomarkerPerformance.html#compare-several-candidate-proteins)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- c("Ab_42", "tau", "p_tau", "Serum_Amyloid_P", "AXL")
    BiomarkerScreen <- Biomarker_ScreenPerformance(
      data = df_All, outcome_vars = "Diagnosis", biomarker_vars = vars_Biomarkers,
      covariates = "age", positive_level = "Impaired",
      AnalysisSample = "common", codebook = SampleVariableTypes
    )
    BiomarkerScreen$Plots$IncrementalAUC

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/Biomarker_ScreenPerformance.R)

#### Biomarker Performance Estimates

[![Adjusted AUC estimates for five biomarkers, printed over the color
scale.](gallery/add_biomarker_values.png)](https://rdastgh1.github.io/SciDataReportR/gallery/add_biomarker_values.png)

Adjusted AUC estimates for five biomarkers, printed over the color
scale.

[`add_biomarker_values()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnnotations.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/BiomarkerPerformance.html#auc-estimates)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- c("Ab_42", "tau", "p_tau", "Serum_Amyloid_P", "AXL")
    BiomarkerScreen <- Biomarker_ScreenPerformance(
      data = df_All, outcome_vars = "Diagnosis", biomarker_vars = vars_Biomarkers,
      covariates = "age", positive_level = "Impaired",
      AnalysisSample = "common", codebook = SampleVariableTypes
    )
    add_biomarker_values(BiomarkerScreen$Plots$Heatmap)

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/add_biomarker_values.R)

#### Diagnostic Likelihood Ratios

[![Which results are more common in the impaired group? Check how wide
the intervals are for the less common
genotypes.](gallery/DiagnosticLR_PlotForest.png)](https://rdastgh1.github.io/SciDataReportR/gallery/DiagnosticLR_PlotForest.png)

Which results are more common in the impaired group? Check how wide the
intervals are for the less common genotypes.

[`DiagnosticLR_PlotForest()`](https://rdastgh1.github.io/SciDataReportR/reference/DiagnosticLR_PlotForest.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/BiomarkerPerformance.html#likelihood-ratios)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- c("Ab_42", "tau", "p_tau", "Serum_Amyloid_P", "AXL")
    BiomarkerScreen <- Biomarker_ScreenPerformance(
      data = df_All, outcome_vars = "Diagnosis", biomarker_vars = vars_Biomarkers,
      covariates = "age", positive_level = "Impaired",
      AnalysisSample = "common", codebook = SampleVariableTypes
    )
    rows <- BiomarkerScreen$Evaluations[["Diagnosis :: Ab_42"]]$Predictions$Row
    df_Common <- df_All[rows, ]
    lr <- DiagnosticLR_CreateTable(df_Common, "Diagnosis",
      c("sex", "Genotype"), positive_level = "Impaired")
    DiagnosticLR_PlotForest(lr)

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/DiagnosticLR_PlotForest.R)

#### Diagnostic Performance by Test

[![Diagnostic likelihood ratios for individual sex and genotype
categories relative to
1.](gallery/DiagnosticLR_PlotHeatmap.png)](https://rdastgh1.github.io/SciDataReportR/gallery/DiagnosticLR_PlotHeatmap.png)

Diagnostic likelihood ratios for individual sex and genotype categories
relative to 1.

[`DiagnosticLR_PlotHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/DiagnosticLR_PlotHeatmap.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/BiomarkerPerformance.html#likelihood-ratios)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- c("Ab_42", "tau", "p_tau", "Serum_Amyloid_P", "AXL")
    BiomarkerScreen <- Biomarker_ScreenPerformance(
      data = df_All, outcome_vars = "Diagnosis", biomarker_vars = vars_Biomarkers,
      covariates = "age", positive_level = "Impaired",
      AnalysisSample = "common", codebook = SampleVariableTypes
    )
    rows <- BiomarkerScreen$Evaluations[["Diagnosis :: Ab_42"]]$Predictions$Row
    df_Common <- df_All[rows, ]
    lr <- DiagnosticLR_CreateTable(df_Common, "Diagnosis",
      c("sex", "Genotype"), positive_level = "Impaired")
    DiagnosticLR_PlotHeatmap(lr)$DiagnosticLR

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/DiagnosticLR_PlotHeatmap.R)

[Back to topics](#visualization-gallery)

### Dimension Reduction

#### Variance Explained by Principal Components

[![The first two components explain 40.5% of the variance in 114
biomarkers. It takes 39 to reach
85%.](gallery/PCA_CreateObject.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PCA_CreateObject.png)

The first two components explain 40.5% of the variance in 114
biomarkers. It takes 39 to reach 85%.

[`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html#optional-analysis-with-pca)

Show R code

    library(SciDataReportR)
    library(dplyr)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- SampleVariableTypes %>%
      filter(Category == "Lab Measures") %>%
      arrange(Subcategory, Label) %>%
      pull(Variable)

    stopifnot(!anyDuplicated(vars_Biomarkers),
              all(vars_Biomarkers %in% names(df_All)))
    complete <- vapply(df_All[vars_Biomarkers],
      function(x) all(is.finite(x)) && sd(x) > 0, logical(1))
    vars_Complete <- vars_Biomarkers[complete]
    index <- match(vars_Complete, SampleVariableTypes$Variable)
    stopifnot(!anyDuplicated(SampleVariableTypes$Variable), !anyNA(index),
              !anyNA(SampleVariableTypes$MarkerGroup[index]))

    PCA <- PCA_CreateObject(
      df_All, variables = vars_Complete,
      VariableCategories = SampleVariableTypes$MarkerGroup[index],
      variance_threshold = 0.85, rotate = "varimax"
    )
    PCA$p_scree +
      ggplot2::scale_x_discrete(breaks = paste0("PC", c(1, 20, 39, 60, 80, 100, 114))) +
      ggplot2::scale_y_continuous(labels = scales::label_percent()) +
      ggplot2::labs(x = "Component before rotation", y = "Variance explained")

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PCA_CreateObject.R)

#### Biomarker Loadings After Varimax Rotation

[![Compare all 114 biomarkers across 39 components. Color shows the
marker group. Longer lines indicate stronger
loadings.](gallery/PCA_CreateObject-1.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PCA_CreateObject-1.png)

Compare all 114 biomarkers across 39 components. Color shows the marker
group. Longer lines indicate stronger loadings.

[`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html#loadings)

Show R code

    library(SciDataReportR)
    library(dplyr)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- SampleVariableTypes %>%
      filter(Category == "Lab Measures") %>%
      arrange(Subcategory, Label) %>%
      pull(Variable)

    stopifnot(!anyDuplicated(vars_Biomarkers),
              all(vars_Biomarkers %in% names(df_All)))
    complete <- vapply(df_All[vars_Biomarkers],
      function(x) all(is.finite(x)) && sd(x) > 0, logical(1))
    vars_Complete <- vars_Biomarkers[complete]
    index <- match(vars_Complete, SampleVariableTypes$Variable)
    stopifnot(!anyDuplicated(SampleVariableTypes$Variable), !anyNA(index),
              !anyNA(SampleVariableTypes$MarkerGroup[index]))

    PCA <- PCA_CreateObject(
      df_All, variables = vars_Complete,
      VariableCategories = SampleVariableTypes$MarkerGroup[index],
      variance_threshold = 0.85, rotate = "varimax"
    )
    PCA$Lollipop +
      ggplot2::theme(legend.position = "bottom", panel.spacing = grid::unit(2, "pt")) +
      ggplot2::labs(color = NULL) +
      ggplot2::guides(color = ggplot2::guide_legend(nrow = 1)) +
      ggplot2::scale_y_continuous(breaks = 0)

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PCA_CreateObject-1.R)

#### Three-Dimensional PCA ScoresInteractive

[![Rotate the first three axes to see how much the two diagnostic groups
overlap. Hover to check age and sex for each of the 333
participants.](gallery/PCA_Plot.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PCA_Plot.md)

Rotate the first three axes to see how much the two diagnostic groups
overlap. Hover to check age and sex for each of the 333 participants.

[`PCA_Plot()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Plot.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html#scores)

Show R code

    library(SciDataReportR)
    library(dplyr)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- SampleVariableTypes %>%
      filter(Category == "Lab Measures") %>%
      arrange(Subcategory, Label) %>%
      pull(Variable)

    stopifnot(!anyDuplicated(vars_Biomarkers),
              all(vars_Biomarkers %in% names(df_All)))
    complete <- vapply(df_All[vars_Biomarkers],
      function(x) all(is.finite(x)) && sd(x) > 0, logical(1))
    vars_Complete <- vars_Biomarkers[complete]
    index <- match(vars_Complete, SampleVariableTypes$Variable)
    stopifnot(!anyDuplicated(SampleVariableTypes$Variable), !anyNA(index),
              !anyNA(SampleVariableTypes$MarkerGroup[index]))

    PCA <- PCA_CreateObject(
      df_All, variables = vars_Complete,
      VariableCategories = SampleVariableTypes$MarkerGroup[index],
      variance_threshold = 0.85, rotate = "varimax"
    )
    PCA_Plot(PCA, component_indices = c("RC1", "RC2", "RC3"),
             Var = "Diagnosis", ColorType = "factor", HoverVars = c("age", "sex"))

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PCA_Plot.R)

#### Multiple Correspondence Analysis

[![Variation explained by the dimensions of diagnosis and APOE
genotype.](gallery/MCA_CreateObject.png)](https://rdastgh1.github.io/SciDataReportR/gallery/MCA_CreateObject.png)

Variation explained by the dimensions of diagnosis and APOE genotype.

[`MCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/MCA_CreateObject.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/reference/MCA_CreateObject.html#ref-examples)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)

    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

    mca <- MCA_CreateObject(
      df_All,
      variables = c("Diagnosis", "Genotype")
    )

    # Variance explained by MCA dimensions
    mca$p_scree

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/MCA_CreateObject.R)

#### UMAP of Biomarker Measurements

[![Look for participants with similar profiles across 114 biomarkers.
Diagnosis supplies the colors after UMAP places all 333
participants.](gallery/PlotEmbedding.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotEmbedding.png)

Look for participants with similar profiles across 114 biomarkers.
Diagnosis supplies the colors after UMAP places all 333 participants.

[`PlotEmbedding()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotEmbedding.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html#biomarker-umap)

Show R code

    library(SciDataReportR)
    library(dplyr)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Biomarkers <- SampleVariableTypes %>%
      filter(Category == "Lab Measures") %>%
      arrange(Subcategory, Label) %>%
      pull(Variable)

    stopifnot(!anyDuplicated(vars_Biomarkers),
              all(vars_Biomarkers %in% names(df_All)))
    complete <- vapply(df_All[vars_Biomarkers],
      function(x) all(is.finite(x)) && sd(x) > 0, logical(1))
    vars_Complete <- vars_Biomarkers[complete]
    embedding <- UMAP_CreateObject(df_All, variables = vars_Complete)
    PlotEmbedding(embedding, group_var = "Diagnosis")

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotEmbedding.R)

#### Standardized Measurements

[![Six biomarkers are now in standard deviation units. Standardizing
changes the units and preserves the shape of each
distribution.](gallery/ZScore_CreateObject.png)](https://rdastgh1.github.io/SciDataReportR/gallery/ZScore_CreateObject.png)

Six biomarkers are now in standard deviation units. Standardizing
changes the units and preserves the shape of each distribution.

[`ZScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_CreateObject.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html#other-scores)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    vars_Selected <- c("AXL", "Adiponectin", "Ferritin", "MMP7", "tau", "p_tau")
    z_obj <- ZScore_CreateObject(df_All, variables = vars_Selected)
    PlotContinuousDistributions(z_obj$CombinedData, variables = z_obj$ScoreNames, ncol = 3)

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/ZScore_CreateObject.R)

[Back to topics](#visualization-gallery)

### Longitudinal Analysis

#### Observation Times

[![Actual collection dates for four scheduled visits in
2024.](gallery/PlotTimeDistribution.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotTimeDistribution.png)

Actual collection dates for four scheduled visits in 2024.

[`PlotTimeDistribution()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotTimeDistribution.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/longitudinal-analysis.html#schedule)

Show R code

    library(SciDataReportR)
    library(dplyr)
    set.seed(2024)
    df_Visits <- expand.grid(ID = 1:30, Visit = 0:3)
    n <- nrow(df_Visits)
    baseline <- rnorm(30, 72, 6)
    trend <- rnorm(30, 0, 1.5)
    df_Visits <- df_Visits %>%
      mutate(
        Day = 90 * Visit + ifelse(Visit == 0, 0, sample(-18:18, n, replace = TRUE)),
        VisitDate = as.Date("2024-01-01") + 2 * ID + Day,
        Pulse = round(baseline[ID] + trend[ID] * Visit + rnorm(n, sd = 3)),
        Ferritin = round(exp(4 + rnorm(30, sd = 0.25)[ID] + rnorm(n, sd = 0.1))),
        Fatigue = as.integer(rnorm(30)[ID] + rnorm(n) > 0.5),
        Symptoms = factor(Fatigue, labels = c("No fatigue", "Fatigue"))
      ) %>%
      filter(!(Visit == 2 & ID %% 7 == 0))
    df_Visits$Ferritin[df_Visits$ID == 5 & df_Visits$Visit == 1] <- 450
    df_Visits$Ferritin[df_Visits$ID == 8 & df_Visits$Visit == 2] <- NA
    df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == 2] <- 108
    df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == 3] <- 48
    attr(df_Visits$Day, "label") <- "Days since baseline"
    attr(df_Visits$Pulse, "label") <- "Resting pulse (beats/min)"
    attr(df_Visits$Ferritin, "label") <- "Ferritin (ng/mL)"
    PlotTimeDistribution(df_Visits, DateVariable = "VisitDate")

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotTimeDistribution.R)

#### Sampling Schedule

[![Four participants missed the six-month visit. A missing lab result at
a recorded visit is a separate
issue.](gallery/PlotSamplingSchedule.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSamplingSchedule.png)

Four participants missed the six-month visit. A missing lab result at a
recorded visit is a separate issue.

[`PlotSamplingSchedule()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureTrajectories.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/longitudinal-analysis.html#schedule)

Show R code

    library(SciDataReportR)
    library(dplyr)
    set.seed(2024)
    df_Visits <- expand.grid(ID = 1:30, Visit = 0:3)
    n <- nrow(df_Visits)
    baseline <- rnorm(30, 72, 6)
    trend <- rnorm(30, 0, 1.5)
    df_Visits <- df_Visits %>%
      mutate(
        Day = 90 * Visit + ifelse(Visit == 0, 0, sample(-18:18, n, replace = TRUE)),
        VisitDate = as.Date("2024-01-01") + 2 * ID + Day,
        Pulse = round(baseline[ID] + trend[ID] * Visit + rnorm(n, sd = 3)),
        Ferritin = round(exp(4 + rnorm(30, sd = 0.25)[ID] + rnorm(n, sd = 0.1))),
        Fatigue = as.integer(rnorm(30)[ID] + rnorm(n) > 0.5),
        Symptoms = factor(Fatigue, labels = c("No fatigue", "Fatigue"))
      ) %>%
      filter(!(Visit == 2 & ID %% 7 == 0))
    df_Visits$Ferritin[df_Visits$ID == 5 & df_Visits$Visit == 1] <- 450
    df_Visits$Ferritin[df_Visits$ID == 8 & df_Visits$Visit == 2] <- NA
    df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == 2] <- 108
    df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == 3] <- 48
    attr(df_Visits$Day, "label") <- "Days since baseline"
    attr(df_Visits$Pulse, "label") <- "Resting pulse (beats/min)"
    attr(df_Visits$Ferritin, "label") <- "Ferritin (ng/mL)"
    schedule <- PlotSamplingSchedule(df_Visits, "ID", "Day")
    schedule$sampling

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSamplingSchedule.R)

#### Individual Measurement Trajectories

[![Resting pulse over time for 30 participants with irregular
follow-up.](gallery/PlotFeatureTrajectories.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotFeatureTrajectories.png)

Resting pulse over time for 30 participants with irregular follow-up.

[`PlotFeatureTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureTrajectories.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/longitudinal-analysis.html#trajectories)

Show R code

    library(SciDataReportR)
    library(dplyr)
    set.seed(2024)
    df_Visits <- expand.grid(ID = 1:30, Visit = 0:3)
    n <- nrow(df_Visits)
    baseline <- rnorm(30, 72, 6)
    trend <- rnorm(30, 0, 1.5)
    df_Visits <- df_Visits %>%
      mutate(
        Day = 90 * Visit + ifelse(Visit == 0, 0, sample(-18:18, n, replace = TRUE)),
        VisitDate = as.Date("2024-01-01") + 2 * ID + Day,
        Pulse = round(baseline[ID] + trend[ID] * Visit + rnorm(n, sd = 3)),
        Ferritin = round(exp(4 + rnorm(30, sd = 0.25)[ID] + rnorm(n, sd = 0.1))),
        Fatigue = as.integer(rnorm(30)[ID] + rnorm(n) > 0.5),
        Symptoms = factor(Fatigue, labels = c("No fatigue", "Fatigue"))
      ) %>%
      filter(!(Visit == 2 & ID %% 7 == 0))
    df_Visits$Ferritin[df_Visits$ID == 5 & df_Visits$Visit == 1] <- 450
    df_Visits$Ferritin[df_Visits$ID == 8 & df_Visits$Visit == 2] <- NA
    df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == 2] <- 108
    df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == 3] <- 48
    attr(df_Visits$Day, "label") <- "Days since baseline"
    attr(df_Visits$Pulse, "label") <- "Resting pulse (beats/min)"
    attr(df_Visits$Ferritin, "label") <- "Ferritin (ng/mL)"
    PlotFeatureTrajectories(df_Visits, "Pulse", "ID", "Day")

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotFeatureTrajectories.R)

#### Longitudinal Outliers

[![The drop in ferritin between days 102 and 190 flags both measurements
for participant
5.](gallery/Anomaly_PlotTrajectories.png)](https://rdastgh1.github.io/SciDataReportR/gallery/Anomaly_PlotTrajectories.png)

The drop in ferritin between days 102 and 190 flags both measurements
for participant 5.

[`Anomaly_PlotTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_PlotTrajectories.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/longitudinal-analysis.html#outliers)

Show R code

    library(SciDataReportR)
    library(dplyr)
    set.seed(2024)
    df_Visits <- expand.grid(ID = 1:30, Visit = 0:3)
    n <- nrow(df_Visits)
    baseline <- rnorm(30, 72, 6)
    trend <- rnorm(30, 0, 1.5)
    df_Visits <- df_Visits %>%
      mutate(
        Day = 90 * Visit + ifelse(Visit == 0, 0, sample(-18:18, n, replace = TRUE)),
        VisitDate = as.Date("2024-01-01") + 2 * ID + Day,
        Pulse = round(baseline[ID] + trend[ID] * Visit + rnorm(n, sd = 3)),
        Ferritin = round(exp(4 + rnorm(30, sd = 0.25)[ID] + rnorm(n, sd = 0.1))),
        Fatigue = as.integer(rnorm(30)[ID] + rnorm(n) > 0.5),
        Symptoms = factor(Fatigue, labels = c("No fatigue", "Fatigue"))
      ) %>%
      filter(!(Visit == 2 & ID %% 7 == 0))
    df_Visits$Ferritin[df_Visits$ID == 5 & df_Visits$Visit == 1] <- 450
    df_Visits$Ferritin[df_Visits$ID == 8 & df_Visits$Visit == 2] <- NA
    df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == 2] <- 108
    df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == 3] <- 48
    attr(df_Visits$Day, "label") <- "Days since baseline"
    attr(df_Visits$Pulse, "label") <- "Resting pulse (beats/min)"
    attr(df_Visits$Ferritin, "label") <- "Ferritin (ng/mL)"
    longitudinal <- Anomaly_DetectLongitudinal(
      df_Visits, "Ferritin", "ID", "Day", methods = "change"
    )
    df_Flagged <- subset(longitudinal$Results, Flag & Method == "change")
    df_Flagged[c("ID", "Day", "Score")]
    plots <- Anomaly_PlotTrajectories(
      longitudinal, participants = 5, variables = "Ferritin",
      top_n = length(unique(df_Flagged$.Row))
    )
    plots[[1]]

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/Anomaly_PlotTrajectories.R)

#### Reliable Change Across Visits

[![Changes in pulse at three follow-ups. Color identifies reliable
increases and
decreases.](gallery/RCI_CreateObject.png)](https://rdastgh1.github.io/SciDataReportR/gallery/RCI_CreateObject.png)

Changes in pulse at three follow-ups. Color identifies reliable
increases and decreases.

[`RCI_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/RCI_CreateObject.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/longitudinal-analysis.html#reliable-change)

Show R code

    library(SciDataReportR)
    library(dplyr)
    set.seed(2024)
    df_Visits <- expand.grid(ID = 1:30, Visit = 0:3)
    n <- nrow(df_Visits)
    baseline <- rnorm(30, 72, 6)
    trend <- rnorm(30, 0, 1.5)
    df_Visits <- df_Visits %>%
      mutate(
        Day = 90 * Visit + ifelse(Visit == 0, 0, sample(-18:18, n, replace = TRUE)),
        VisitDate = as.Date("2024-01-01") + 2 * ID + Day,
        Pulse = round(baseline[ID] + trend[ID] * Visit + rnorm(n, sd = 3)),
        Ferritin = round(exp(4 + rnorm(30, sd = 0.25)[ID] + rnorm(n, sd = 0.1))),
        Fatigue = as.integer(rnorm(30)[ID] + rnorm(n) > 0.5),
        Symptoms = factor(Fatigue, labels = c("No fatigue", "Fatigue"))
      ) %>%
      filter(!(Visit == 2 & ID %% 7 == 0))
    df_Visits$Ferritin[df_Visits$ID == 5 & df_Visits$Visit == 1] <- 450
    df_Visits$Ferritin[df_Visits$ID == 8 & df_Visits$Visit == 2] <- NA
    df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == 2] <- 108
    df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == 3] <- 48
    attr(df_Visits$Day, "label") <- "Days since baseline"
    attr(df_Visits$Pulse, "label") <- "Resting pulse (beats/min)"
    attr(df_Visits$Ferritin, "label") <- "Ferritin (ng/mL)"
    rci <- RCI_CreateObject(
      data = subset(df_Visits, ID <= 24), variables = "Pulse", DataFormat = "long",
      id_var = "ID", VisitColumn = "Visit", BaselineVisit = 0
    )
    rci$Plots$Spaghetti$Pulse

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/RCI_CreateObject.R)

#### Swimmer Plot

[![Fatigue status from each observation to the following
visit.](gallery/PlotTimeSwimmer.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotTimeSwimmer.png)

Fatigue status from each observation to the following visit.

[`PlotTimeSwimmer()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotTimeSwimmer.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/longitudinal-analysis.html#swimmers)

Show R code

    library(SciDataReportR)
    library(dplyr)
    set.seed(2024)
    df_Visits <- expand.grid(ID = 1:30, Visit = 0:3)
    n <- nrow(df_Visits)
    baseline <- rnorm(30, 72, 6)
    trend <- rnorm(30, 0, 1.5)
    df_Visits <- df_Visits %>%
      mutate(
        Day = 90 * Visit + ifelse(Visit == 0, 0, sample(-18:18, n, replace = TRUE)),
        VisitDate = as.Date("2024-01-01") + 2 * ID + Day,
        Pulse = round(baseline[ID] + trend[ID] * Visit + rnorm(n, sd = 3)),
        Ferritin = round(exp(4 + rnorm(30, sd = 0.25)[ID] + rnorm(n, sd = 0.1))),
        Fatigue = as.integer(rnorm(30)[ID] + rnorm(n) > 0.5),
        Symptoms = factor(Fatigue, labels = c("No fatigue", "Fatigue"))
      ) %>%
      filter(!(Visit == 2 & ID %% 7 == 0))
    df_Visits$Ferritin[df_Visits$ID == 5 & df_Visits$Visit == 1] <- 450
    df_Visits$Ferritin[df_Visits$ID == 8 & df_Visits$Visit == 2] <- NA
    df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == 2] <- 108
    df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == 3] <- 48
    attr(df_Visits$Day, "label") <- "Days since baseline"
    attr(df_Visits$Pulse, "label") <- "Resting pulse (beats/min)"
    attr(df_Visits$Ferritin, "label") <- "Ferritin (ng/mL)"
    PlotTimeSwimmer(df_Visits, id_var = "ID", time_var = "Day",
      State = "Symptoms", Format = "state_path", sort_by = "duration", time_unit = "days")

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotTimeSwimmer.R)

#### Transitions Between Visits

[![Triangles mark changes in fatigue status. Aligning by visit number
hides differences in the time between
visits.](gallery/PlotSwimmerTransitions.png)](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSwimmerTransitions.png)

Triangles mark changes in fatigue status. Aligning by visit number hides
differences in the time between visits.

[`PlotSwimmerTransitions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSwimmerTransitions.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/longitudinal-analysis.html#swimmers)

Show R code

    library(SciDataReportR)
    library(dplyr)
    set.seed(2024)
    df_Visits <- expand.grid(ID = 1:30, Visit = 0:3)
    n <- nrow(df_Visits)
    baseline <- rnorm(30, 72, 6)
    trend <- rnorm(30, 0, 1.5)
    df_Visits <- df_Visits %>%
      mutate(
        Day = 90 * Visit + ifelse(Visit == 0, 0, sample(-18:18, n, replace = TRUE)),
        VisitDate = as.Date("2024-01-01") + 2 * ID + Day,
        Pulse = round(baseline[ID] + trend[ID] * Visit + rnorm(n, sd = 3)),
        Ferritin = round(exp(4 + rnorm(30, sd = 0.25)[ID] + rnorm(n, sd = 0.1))),
        Fatigue = as.integer(rnorm(30)[ID] + rnorm(n) > 0.5),
        Symptoms = factor(Fatigue, labels = c("No fatigue", "Fatigue"))
      ) %>%
      filter(!(Visit == 2 & ID %% 7 == 0))
    df_Visits$Ferritin[df_Visits$ID == 5 & df_Visits$Visit == 1] <- 450
    df_Visits$Ferritin[df_Visits$ID == 8 & df_Visits$Visit == 2] <- NA
    df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == 2] <- 108
    df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == 3] <- 48
    attr(df_Visits$Day, "label") <- "Days since baseline"
    attr(df_Visits$Pulse, "label") <- "Resting pulse (beats/min)"
    attr(df_Visits$Ferritin, "label") <- "Ferritin (ng/mL)"
    PlotSwimmerTransitions(df_Visits, id_var = ID, time_var = Visit,
      status_var = Fatigue, order_participants_by = "first_transition")

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/PlotSwimmerTransitions.R)

#### Frequency of Transitions

[![Counts of participants reporting fatigue, onset and resolution during
follow-up.](gallery/SummarizeTransitions.png)](https://rdastgh1.github.io/SciDataReportR/gallery/SummarizeTransitions.png)

Counts of participants reporting fatigue, onset and resolution during
follow-up.

[`SummarizeTransitions()`](https://rdastgh1.github.io/SciDataReportR/reference/SummarizeTransitions.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/longitudinal-analysis.html#swimmers)

Show R code

    library(SciDataReportR)
    library(dplyr)
    set.seed(2024)
    df_Visits <- expand.grid(ID = 1:30, Visit = 0:3)
    n <- nrow(df_Visits)
    baseline <- rnorm(30, 72, 6)
    trend <- rnorm(30, 0, 1.5)
    df_Visits <- df_Visits %>%
      mutate(
        Day = 90 * Visit + ifelse(Visit == 0, 0, sample(-18:18, n, replace = TRUE)),
        VisitDate = as.Date("2024-01-01") + 2 * ID + Day,
        Pulse = round(baseline[ID] + trend[ID] * Visit + rnorm(n, sd = 3)),
        Ferritin = round(exp(4 + rnorm(30, sd = 0.25)[ID] + rnorm(n, sd = 0.1))),
        Fatigue = as.integer(rnorm(30)[ID] + rnorm(n) > 0.5),
        Symptoms = factor(Fatigue, labels = c("No fatigue", "Fatigue"))
      ) %>%
      filter(!(Visit == 2 & ID %% 7 == 0))
    df_Visits$Ferritin[df_Visits$ID == 5 & df_Visits$Visit == 1] <- 450
    df_Visits$Ferritin[df_Visits$ID == 8 & df_Visits$Visit == 2] <- NA
    df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == 2] <- 108
    df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == 3] <- 48
    attr(df_Visits$Day, "label") <- "Days since baseline"
    attr(df_Visits$Pulse, "label") <- "Resting pulse (beats/min)"
    attr(df_Visits$Ferritin, "label") <- "Ferritin (ng/mL)"
    transitions <- SummarizeTransitions(df_Visits, id_var = ID, time_var = Visit,
      status_var = Fatigue)
    transitions$condition_summary
    transitions$Plots$ConditionCascade

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/SummarizeTransitions.R)

#### Observed and Interpolated Measurements

[![The pulse on day 135 is an estimate between two measurements. Check
how many days separate the observations on either
side.](gallery/InterpolateLongitudinalData.png)](https://rdastgh1.github.io/SciDataReportR/gallery/InterpolateLongitudinalData.png)

The pulse on day 135 is an estimate between two measurements. Check how
many days separate the observations on either side.

[`InterpolateLongitudinalData()`](https://rdastgh1.github.io/SciDataReportR/reference/InterpolateLongitudinalData.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/longitudinal-analysis.html#interpolation)

Show R code

    library(SciDataReportR)
    library(dplyr)
    set.seed(2024)
    df_Visits <- expand.grid(ID = 1:30, Visit = 0:3)
    n <- nrow(df_Visits)
    baseline <- rnorm(30, 72, 6)
    trend <- rnorm(30, 0, 1.5)
    df_Visits <- df_Visits %>%
      mutate(
        Day = 90 * Visit + ifelse(Visit == 0, 0, sample(-18:18, n, replace = TRUE)),
        VisitDate = as.Date("2024-01-01") + 2 * ID + Day,
        Pulse = round(baseline[ID] + trend[ID] * Visit + rnorm(n, sd = 3)),
        Ferritin = round(exp(4 + rnorm(30, sd = 0.25)[ID] + rnorm(n, sd = 0.1))),
        Fatigue = as.integer(rnorm(30)[ID] + rnorm(n) > 0.5),
        Symptoms = factor(Fatigue, labels = c("No fatigue", "Fatigue"))
      ) %>%
      filter(!(Visit == 2 & ID %% 7 == 0))
    df_Visits$Ferritin[df_Visits$ID == 5 & df_Visits$Visit == 1] <- 450
    df_Visits$Ferritin[df_Visits$ID == 8 & df_Visits$Visit == 2] <- NA
    df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == 2] <- 108
    df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == 3] <- 48
    attr(df_Visits$Day, "label") <- "Days since baseline"
    attr(df_Visits$Pulse, "label") <- "Resting pulse (beats/min)"
    attr(df_Visits$Ferritin, "label") <- "Ferritin (ng/mL)"
    result <- InterpolateLongitudinalData(
      df_Visits, id_var = "ID", time_var = "Day", variables = "Pulse",
      target_times = 135, time_unit = "days", method = "linear", max_gap = 130,
      plot_variables = "Pulse", plot_participants = "1"
    )
    result$Plots$Trajectories[[1]]

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/InterpolateLongitudinalData.R)

[Back to topics](#visualization-gallery)

### Combining Figures

#### Combining Related Plots

[![Diagnosis by genotype and the association between age and AXL shown
side by
side.](gallery/AssemblePlots.png)](https://rdastgh1.github.io/SciDataReportR/gallery/AssemblePlots.png)

Diagnosis by genotype and the association between age and AXL shown side
by side.

[`AssemblePlots()`](https://rdastgh1.github.io/SciDataReportR/reference/AssemblePlots.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/associations.html#combine)

Show R code

    library(SciDataReportR)
    data(SampleData)
    data(SampleVariableTypes)
    df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
    p_Categorical <- PlotAssociations(df_All, "Diagnosis", "Genotype")
    p_Continuous <- PlotAssociations(df_All, "age", "AXL")

    # Keep the subtitles short enough to fit side by side.
    p_Categorical <- p_Categorical + ggplot2::labs(
      subtitle = sub(", Cramer's V", "\nCramer's V", p_Categorical$labels$subtitle, fixed = TRUE)
    )
    p_Continuous <- p_Continuous + ggplot2::labs(
      subtitle = sprintf("Pearson r = %.2f, p = %.3f", p_Continuous$Results$Estimate,
                         p_Continuous$Results$PValue)
    )
    AssemblePlots(
      list(
        "Diagnosis and genotype" = p_Categorical,
        "Age and AXL" = p_Continuous
      ),
      ncol = 2,
      CollectLegend = FALSE,
      Labels = c("A", "B")
    )

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/AssemblePlots.R)

[Back to topics](#visualization-gallery)

## Comparing and Merging Datasets

### Compare two exports

Use
[Dataset_Compare()](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_Compare.md)
to identify records added or removed, new variables and values that
changed for the same participant. Review individual changes with
[Dataset_ExploreComparison()](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_ExploreComparison.md).

#### Changes Between Dataset Versions

[![The row count stayed the same, but one record was added and one
disappeared. The same thing happened to the
columns.](gallery/Dataset_Compare.png)](https://rdastgh1.github.io/SciDataReportR/gallery/Dataset_Compare.png)

The row count stayed the same, but one record was added and one
disappeared. The same thing happened to the columns.

[`Dataset_Compare()`](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_Compare.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/merge-qc-workflow.html#compare-exports)

Show R code

    library(SciDataReportR)
    df_Old <- data.frame(
      ParticipantID = 1:5, Ab_42 = c(30, 42, 37, 49, 51),
      Visit = rep("Baseline", 5)
    )
    df_New <- data.frame(
      ParticipantID = 2:6, Ab_42 = c(42, 39, 49, 51, 55),
      CollectionYear = rep(2025, 5)
    )
    comparison <- Dataset_Compare(df_Old, df_New, keys = "ParticipantID")
    comparison$Summary
    comparison$ModifiedValues
    comparison$Plots$StructureChanges

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/Dataset_Compare.R)

### Match a lab draw to a visit

Use
[Merge_SafeMerge()](https://rdastgh1.github.io/SciDataReportR/reference/Merge_SafeMerge.md)
to match each participant to the lab draw closest to enrollment. Check
the time between the two dates. [See full
example](https://rdastgh1.github.io/SciDataReportR/articles/merge-qc-workflow.html#keep-the-visit-closest-to-enrollment)

### Validate a merge

Use
[Merge_Validate()](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md)
to check missing IDs, duplicates, unmatched participants and conflicting
values. Inspect the records with
[Merge_ExploreValidation()](https://rdastgh1.github.io/SciDataReportR/reference/Merge_ExploreValidation.md).

#### Merge Validation

[![Which IDs appear in only one file? Check the missing matches and
repeated IDs before interpreting the row
count.](gallery/Merge_PlotValidation.png)](https://rdastgh1.github.io/SciDataReportR/gallery/Merge_PlotValidation.png)

Which IDs appear in only one file? Check the missing matches and
repeated IDs before interpreting the row count.

[`Merge_PlotValidation()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_PlotValidation.md)[See
full
example](https://rdastgh1.github.io/SciDataReportR/articles/merge-qc-workflow.html#the-same-merge-as-figures)

Show R code

    library(SciDataReportR)
    set.seed(1)

    # `site` comes from both sources and disagrees, leaving a site.x/site.y pair
    df_Left <- data.frame(
      id = 1:50,
      site = sample(c("A", "B"), 50, replace = TRUE),
      x = rnorm(50)
    )
    df_Right <- data.frame(
      id = c(1:45, 101:105),
      site = sample(c("A", "B"), 50, replace = TRUE),
      y = rnorm(50)
    )
    df_Merged <- merge(df_Left, df_Right, by = "id")

    validation <- Merge_Validate(df_Left, df_Right, df_Merged, keys = "id")

    diagnostics <- Merge_PlotValidation(
      validation,
      Plot = "All",
      interactive = FALSE
    )

    # Merge-check status, key coverage, join audit, agreement, and conflicts
    diagnostics$Coverage

[Download R
script](https://rdastgh1.github.io/SciDataReportR/gallery/Merge_PlotValidation.R)
