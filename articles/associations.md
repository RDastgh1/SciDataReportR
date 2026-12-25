# Associations and interactions

Start with diagnosis and APOE genotype. Then consider how the choice of
plot changes when one or both variables are continuous. The last example
compares slopes between groups.

``` r

library(SciDataReportR)
```

``` r

data(SampleData)
data(SampleVariableTypes)
```

> **Note**
>
> The data and codebook are `SampleData` and `SampleVariableTypes`. The
> symptom examples use simulated data. The age-by-sex interactions use
> `SampleData`.

``` r

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
```

## Diagnosis by genotype

[`PlotAssociations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAssociations.md)
uses `ggstatsplot` to draw the plot. Each bar shows the percentages in
the two diagnostic groups for one genotype. The subtitle tests whether
those percentages differ across genotypes.

``` r

bars <- PlotAssociations(df_All, "Diagnosis", "Genotype")
bars
```

![Percentages of control and impaired participants within each APOE
genotype.](associations_files/figure-html/AssociationBars-1.png)

``` r

bars$Results[c("Test", "MinExpected", "PValue", "N")]
```

    # A tibble: 1 × 4
      Test          MinExpected   PValue     N
      <chr>               <dbl>    <dbl> <int>
    1 Fisher (sim.)       0.547 0.000500   333

Some expected counts are below five. The overall test uses Fisher’s test
with 10,000 simulations because there are more than two genotypes. For
comparisons with E3E3, see [Pairwise
comparisons](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#genotype-matrix).

### Combine related figures

Use separate legends when the panels show different variables. The
scatter plot reports the Pearson correlation between age and AXL.

``` r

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
```

![Diagnosis percentages by genotype next to a scatter plot of age and
AXL.](associations_files/figure-html/CombineAssociations-1.png)

## Binary and continuous variables

A point-biserial correlation compares a binary variable with a
continuous measurement. Check `BinaryMapping` before interpreting the
sign. A positive value means the group coded 1 has a higher mean.

``` r

fit <- PlotPointCorrelationsHeatmap(
  data = df_All, CatVars = c("Diagnosis", "sex"),
  ContVars = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7"), fdr_scope = "per_predictor"
)
fit$BinaryMapping
```

       Variable     Label PositiveLevel NegativeLevel
    1 Diagnosis Diagnosis      Impaired       Control
    2       sex       Sex          Male        Female

``` r

fit$FDRCorrected$plot
```

![Point-biserial correlations of eight biomarkers with diagnosis and
sex.](associations_files/figure-html/PointCorrelations-1.png)

To compare the same groups after accounting for age, use the adjusted
models below. The effect size describes the magnitude of a difference.
Look at group means for the direction.

``` r

fit <- PlotAnovaRelationshipsMatrix(
  data = df_All, CatVars = c("Diagnosis", "sex"),
  ContVars = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7"), covariates = "age",
  fdr_scope = "per_outcome"
)
fit$FDRCorrected$plot
```

![Biomarker differences by diagnosis or sex after adjustment for
age.](associations_files/figure-html/AdjustedDifferences-1.png)

## Direction of associations

Use the upper triangle to show each pair once. Check which measurements
increase together and which tend to move in opposite directions.

``` r

upper <- PlotDirectionalHeatmaps(
  df_All,
  variables = c("Diagnosis", "sex", "age", "AXL", "Adiponectin",
                "Alpha_1_Antitrypsin", "C_Reactive_Protein", "Cortisol",
                "Insulin", "Leptin"),
  triangle = "upper"
)
upper$FDRCorrected$plot
```

![Positive and negative associations among clinical variables and
biomarkers.](associations_files/figure-html/Directional-1.png)

## Symptoms recorded as present or absent

Use phi coefficients to see which symptoms tend to occur together. In
this simulation, several symptoms depend on the same severity score.

``` r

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
```

            Variable          Label PositiveLevel NegativeLevel
    1        Fatigue        Fatigue       Present        Absent
    2      Dizziness      Dizziness       Present        Absent
    3       Headache       Headache       Present        Absent
    4   Palpitations   Palpitations       Present        Absent
    5         Nausea         Nausea       Present        Absent
    6 Breathlessness Breathlessness       Present        Absent

``` r

fit$FDRCorrected$plot
```

![Phi correlations between six simulated binary
symptoms.](associations_files/figure-html/SymptomPairs-1.png)

Dizziness and palpitations tend to occur together (phi = 0.38). Fatigue
and headache show little association (phi = −0.02). Check
`BinaryMapping` first. Reversing the coding of one symptom reverses the
sign of the coefficient.

For a different question, compare the frequency of each symptom across
sites and treatment groups. Here nausea is more common in the active
group by design.

``` r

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
```

![Associations of headache, nausea and fatigue with site and treatment
group.](associations_files/figure-html/SymptomGroups-1.png)

``` r

with(df_Study, table(Treatment, Nausea))
```

             Nausea
    Treatment   0   1
      Active   94  86
      Placebo 146  34

The heatmap shows the strength of the association. The counts tell you
which group reported more nausea. In this simulation 86 of 180
participants in the active group and 34 of 180 in the placebo group
reported nausea.

## Age and biomarkers by sex

Does the association between age and each biomarker differ by sex? Fit a
separate model for each biomarker in `SampleData`. The interaction term
estimates the difference in slopes (male minus female). Adjust the 127
interaction p-values together.

``` r

vars_Labs <- subset(SampleVariableTypes, Category == "Lab Measures")$Variable
fit <- PlotInteractionEffectsMatrix(
  df_All, interVar = "sex", fdr_scope = "matrix",
  predictor_vars = "age", outcome_vars = vars_Labs
)
df_Interactions <- subset(fit$Results, Term == "Interaction")
df_Interactions <- df_Interactions[order(df_Interactions$PValue), ]
df_Review <- subset(df_Interactions, PValue < 0.05)
df_Review[c("OutcomeLabel", "N", "PValue", "PValueFDR")]
```

    # A tibble: 9 × 4
      OutcomeLabel                                N PValue PValueFDR
      <chr>                                   <int>  <dbl>     <dbl>
    1 C-reactive protein                        322 0.0126     0.508
    2 Interleukin 5                             322 0.0280     0.508
    3 Creatine kinase-MB                        322 0.0331     0.508
    4 Pregnancy-associated plasma protein A     322 0.0389     0.508
    5 Resistin                                  322 0.0409     0.508
    6 Peptide YY                                322 0.0413     0.508
    7 Macrophage inflammatory protein 1 alpha   322 0.0417     0.508
    8 Protein S                                 322 0.0459     0.508
    9 Interleukin 11                            322 0.0479     0.508

Nine interactions have a raw p-value below 0.05. **None meet the 0.05
threshold after FDR correction.** For readability, the plot shows just
these nine biomarkers. Use `fit` above for the adjusted results.

``` r

panel <- PlotInteractionEffectsMatrix(
  df_All, interVar = "sex", predictor_vars = "age", outcome_vars = df_Review$Outcome
)
panel$Unadjusted$plot +
  ggplot2::theme(aspect.ratio = 3) +
  ggplot2::labs(caption = "9 of 127 interactions had raw p < 0.05. None passed FDR correction.")
```

![Differences in age slopes by sex for the nine biomarkers with raw p
below 0.05. None passed FDR
correction.](associations_files/figure-html/InteractionMatrix-1.png)

Color shows the difference in standardized slopes. Hatching means the
two slopes have opposite signs.

### C-reactive protein and age

C-reactive protein had the smallest interaction p-value (raw p = 0.013,
adjusted p = 0.508). Among the 322 participants with both measurements,
the fitted slope is slightly positive in females and negative in males.
With females as the reference, the interaction estimates the male slope
minus the female slope. The question is whether the slopes differ. A
small p-value for one slope alone can’t answer that. This example was
selected after reviewing all 127 results and is exploratory.

``` r

PlotInteractionEffectsContinuous(
  df_All, interVar = "sex", outcome_var = "C_Reactive_Protein", predictor_var = "age",
  adjust = FALSE,
  interaction_results = subset(df_Interactions, Outcome == "C_Reactive_Protein")
)
```

![C-reactive protein increases slightly with age in females and
decreases in males in the sample
data.](associations_files/figure-html/InteractionSlope-1.png)

### Review individual plots from the matrix

[`PlotSigInteractions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSigInteractions.md)
returns an empty list with `PVar = "PValueFDR"` here. To explore the
nine pairs above, select on raw p-values. Each plot still shows the
adjusted p-value from the full analysis. For interleukin 5, the slope
difference is the male slope minus the female slope. See
`plots[["IL_5__age"]]$Results` for each slope, its 95% confidence
interval and the number of participants in each group.

``` r

plots <- PlotSigInteractions(df_All, fit, PVar = "PValue", adjust = FALSE, standardize = FALSE)
names(plots)
```

    [1] "C_Reactive_Protein__age" "IL_5__age"
    [3] "Creatine_Kinase_MB__age" "PAPP_A__age"
    [5] "Resistin__age"           "PYY__age"
    [7] "MIP_1alpha__age"         "Protein_S__age"
    [9] "IL_11__age"             

``` r

plots[["IL_5__age"]]
```

![Exploratory age slopes for interleukin 5 by sex. The interaction did
not pass FDR
correction.](associations_files/figure-html/SelectedSlopes-1.png)

## Reproducibility

Code

``` r

# save.image()
print(sessionInfo())
```

    R version 4.6.2 (2026-10-29)
    Platform: x86_64-pc-linux-gnu
    Running under: Ubuntu 26.04.1 LTS

    Matrix products: default
    BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3
    LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0

    locale:
     [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8
     [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8
     [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C
    [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C

    time zone: UTC
    tzcode source: system (glibc)

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base

    other attached packages:
    [1] SciDataReportR_23.0.0

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6           xfun_0.64              bayestestR_0.20.0
     [4] ggplot2_4.0.5          insight_1.8.0          rstatix_1.1.0
     [7] lattice_0.23-1         paletteer_1.7.1        vctrs_0.7.4
    [10] tools_4.6.2            generics_0.1.4         datawizard_1.5.0
    [13] sandwich_3.1-3         tibble_3.3.1           pkgconfig_2.0.3
    [16] Matrix_1.7-6           ggnewscale_0.5.2       correlation_0.8.8
    [19] RColorBrewer_1.1-3     S7_1.0.1               RcppParallel_6.2.2
    [22] lifecycle_1.0.5        stringr_1.6.0          compiler_4.6.2
    [25] farver_2.1.2           codetools_0.2-20       snakecase_0.11.1
    [28] carData_3.0-6          htmltools_0.5.9        yaml_2.3.12
    [31] Formula_1.2-6          car_3.1-5              pillar_1.11.1
    [34] tidyr_1.3.2            MASS_7.3-66            statsExpressions_2.2.2
    [37] abind_1.4-8            multcomp_1.4-32        nlme_3.1-173
    [40] sjlabelled_1.2.0       tidyselect_1.2.1       digest_0.6.39
    [43] stringi_1.8.9          mvtnorm_1.5-0          gtsummary_2.7.0
    [46] dplyr_1.2.1            purrr_1.3.0            rematch2_2.1.2
    [49] labeling_0.4.3         forcats_1.0.1          splines_4.6.2
    [52] cowplot_1.2.0          ggstatsplot_1.1.4      labelled_2.16.1
    [55] fastmap_1.2.0          grid_4.6.2             cli_3.6.6
    [58] magrittr_2.0.5         utf8_1.2.6             dichromat_2.0-1
    [61] survival_3.8-13        broom_1.0.13           TH.data_1.1-5
    [64] withr_3.0.3            scales_1.4.0           backports_1.5.1
    [67] estimability_2.0.0     rmarkdown_2.33         emmeans_2.0.5
    [70] otel_0.3.0             zoo_1.9-1              hms_1.1.4
    [73] coda_0.19-4.1          evaluate_1.0.5         knitr_1.53
    [76] haven_2.6.1            parameters_0.32.0      mgcv_1.9-4
    [79] rstantools_2.7.1       rlang_1.3.0            ggside_0.4.1
    [82] xtable_1.8-8           glue_1.8.1             effectsize_1.0.3
    [85] jsonlite_2.1.0         R6_2.6.1               prismatic_1.1.2       
