# Evaluating candidate biomarkers

How much does each biomarker add to a model that already includes age?
Compare five biomarkers using the same participants throughout.

``` r

library(SciDataReportR)
library(dplyr)
```

``` r

data(SampleData)
data(SampleVariableTypes)
```

> **Note**
>
> The data and codebook are `SampleData` and `SampleVariableTypes` from
> SciDataReportR.

``` r

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("Ab_42", "tau", "p_tau", "Serum_Amyloid_P", "AXL")
```

## Compare several candidate proteins

Use `AnalysisSample = "common"` to include participants with age,
diagnosis and measurements for all five biomarkers. This leaves 156
participants. The age model now uses the same people in every
comparison.

``` r

BiomarkerScreen <- Biomarker_ScreenPerformance(
  data = df_All, outcome_vars = "Diagnosis", biomarker_vars = vars_Biomarkers,
  covariates = "age", positive_level = "Impaired",
  AnalysisSample = "common", codebook = SampleVariableTypes
)
```

``` r

BiomarkerScreen$PerformanceTable %>%
  select(BiomarkerLabel, N, CovariateAUC, AdjustedAUC, DeltaAUC)
```

    # A tibble: 5 × 5
      BiomarkerLabel                   N CovariateAUC AdjustedAUC DeltaAUC
      <chr>                        <int>        <dbl>       <dbl>    <dbl>
    1 Amyloid beta 42                156        0.502       0.820   0.318
    2 Tau protein                    156        0.502       0.783   0.281
    3 Phosphorylated tau protein     156        0.502       0.701   0.199
    4 Serum amyloid P component      156        0.502       0.550   0.0481
    5 AXL receptor tyrosine kinase   156        0.502       0.536   0.0340

`CovariateAUC` is the area under the ROC curve for age alone.
`AdjustedAUC` is the AUC for age plus one biomarker. Subtract the first
from the second to get `DeltaAUC`. A change of 0.05, for example, means
the AUC increased from 0.70 to 0.75 if the age model started at 0.70.

``` r

BiomarkerScreen$Plots$IncrementalAUC
```

![Change in AUC after adding each of five biomarkers to age in the same
participants.](BiomarkerPerformance_files/figure-html/IncrementalAUC-1.png)

### Adjusted AUC estimates

``` r

add_biomarker_values(BiomarkerScreen$Plots$Heatmap)
```

![Age-adjusted AUC for each biomarker, with the estimates printed in the
cells.](BiomarkerPerformance_files/figure-html/AnnotateAUC-1.png)

## Amyloid beta 42 as a candidate biomarker

Use the original row numbers from the screen to keep the same
participants. Compare age alone, amyloid beta 42 alone and both
together. Lower amyloid beta 42 values are more common in the impaired
group in these data, so use `raw_direction = "lower"` for the
measurement cutoff.

``` r

rows <- BiomarkerScreen$Evaluations[["Diagnosis :: Ab_42"]]$Predictions$Row
df_Common <- df_All[rows, ]
```

``` r

Amyloid42Result <- Biomarker_EvaluatePerformance(
  data = df_Common, outcome_var = "Diagnosis", biomarker_var = "Ab_42",
  covariates = "age", positive_level = "Impaired", raw_direction = "lower",
  codebook = SampleVariableTypes
)
```

``` r

Amyloid42Result$Plots$ROC
```

![ROC curves for age, amyloid beta 42 and the model containing
both.](BiomarkerPerformance_files/figure-html/AmyloidROC-1.png)

### Raw measurements and predicted probabilities

The first cutoff applies directly to the assay result. A value at or
below that cutoff is classified as positive. The second cutoff applies
to the probability from the model with age and amyloid beta 42. Two
participants with the same assay result can have different predicted
probabilities.

``` r

Amyloid42Result$RawBiomarkerThreshold %>%
  select(ThresholdScale, Direction, Threshold, Sensitivity, Specificity)
```

    # A tibble: 1 × 5
      ThresholdScale  Direction Threshold Sensitivity Specificity
      <chr>           <chr>         <dbl>       <dbl>       <dbl>
    1 Amyloid beta 42 <=             11.7       0.756       0.809

``` r

Amyloid42Result$ThresholdTable %>%
  filter(Model == "Adjusted") %>%
  select(ThresholdScale, Direction, Threshold, Sensitivity, Specificity)
```

    # A tibble: 1 × 5
      ThresholdScale        Direction Threshold Sensitivity Specificity
      <chr>                 <chr>         <dbl>       <dbl>       <dbl>
    1 Predicted probability >=            0.343       0.756       0.817

These cutoffs were selected and evaluated in the same data. They
describe this sample. They would need independent validation before
clinical use.

### Calibration and internal validation

AUC measures separation between groups. Calibration compares predicted
probabilities with the proportion observed in each group. Points near
the diagonal indicate close agreement.

``` r

Amyloid42Result$Plots$CalibrationGrouped
```

![Observed proportions in groups of participants with similar predicted
probabilities.](BiomarkerPerformance_files/figure-html/Calibration-1.png)

To estimate performance on held-out observations, fit the models again
using cross-validation. Review `Validation` for the estimates across
folds.

``` r

validated <- Biomarker_EvaluatePerformance(
  df_Common, outcome_var = "Diagnosis", biomarker_var = "Ab_42",
  covariates = "age", positive_level = "Impaired", raw_direction = "lower",
  Validation = "cross_validation", CVFolds = 5, codebook = SampleVariableTypes
)
validated$Validation %>%
  filter(Metric == "AUC") %>%
  select(Model, Apparent, Validated, Successful)
```

    # A tibble: 3 × 4
      Model      Apparent Validated Successful
      <chr>         <dbl>     <dbl>      <int>
    1 Biomarker     0.819     0.817          5
    2 Covariates    0.502     0.352          5
    3 Adjusted      0.820     0.806          5

For the model with age and amyloid beta 42 the AUC is 0.82 in the
original data and about 0.81 using predictions from the five held-out
folds. Compare those values with amyloid beta 42 alone. Does adding age
improve discrimination here? The small difference can change with the
split. These folds all come from the same sample.

## Diagnostic likelihood ratios

For a categorical measurement, compare the proportion with each result
in the impaired group with the proportion in controls. A ratio of 2
means that result was twice as common in the impaired group. Sex and
genotype illustrate the calculation here. Check the confidence intervals
for the less common genotypes.

``` r

lr <- DiagnosticLR_CreateTable(df_Common, "Diagnosis",
  c("sex", "Genotype"), positive_level = "Impaired")
```

``` r

DiagnosticLR_PlotForest(lr)
```

![Likelihood ratios and confidence intervals by sex and genotype
relative to
one.](BiomarkerPerformance_files/figure-html/RatioForest-1.png)

``` r

DiagnosticLR_PlotHeatmap(lr)$DiagnosticLR
```

![Likelihood ratios by category. One means that the proportions in the
two groups are
equal.](BiomarkerPerformance_files/figure-html/RatioMatrix-1.png)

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
    [1] dplyr_1.2.1           SciDataReportR_23.0.0

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6           xfun_0.64              bayestestR_0.20.0
     [4] ggplot2_4.0.5          insight_1.8.0          rstatix_1.1.0
     [7] lattice_0.23-1         paletteer_1.7.1        vctrs_0.7.4
    [10] tools_4.6.2            generics_0.1.4         datawizard_1.5.0
    [13] sandwich_3.1-3         tibble_3.3.1           pkgconfig_2.0.3
    [16] Matrix_1.7-6           RColorBrewer_1.1-3     S7_1.0.1
    [19] gt_1.4.0               RcppParallel_6.2.2     lifecycle_1.0.5
    [22] compiler_4.6.2         farver_2.1.2           codetools_0.2-20
    [25] snakecase_0.11.1       carData_3.0-6          htmltools_0.5.9
    [28] yaml_2.3.12            Formula_1.2-6          car_3.1-5
    [31] pillar_1.11.1          tidyr_1.3.2            MASS_7.3-66
    [34] statsExpressions_2.2.2 abind_1.4-8            multcomp_1.4-32
    [37] sjlabelled_1.2.0       tidyselect_1.2.1       digest_0.6.39
    [40] mvtnorm_1.5-0          gtsummary_2.7.0        purrr_1.3.0
    [43] rematch2_2.1.2         labeling_0.4.3         forcats_1.0.1
    [46] splines_4.6.2          ggstatsplot_1.1.4      labelled_2.16.1
    [49] fastmap_1.2.0          grid_4.6.2             cli_3.6.6
    [52] magrittr_2.0.5         utf8_1.2.6             dichromat_2.0-1
    [55] survival_3.8-13        broom_1.0.13           TH.data_1.1-5
    [58] withr_3.0.3            scales_1.4.0           backports_1.5.1
    [61] estimability_2.0.0     rmarkdown_2.33         emmeans_2.0.5
    [64] otel_0.3.0             zoo_1.9-1              hms_1.1.4
    [67] lpSolve_5.6.23         coda_0.19-4.1          evaluate_1.0.5
    [70] knitr_1.53             haven_2.6.1            parameters_0.32.0
    [73] viridisLite_0.4.3      rstantools_2.7.1       rlang_1.3.0
    [76] Rcpp_1.1.2             xtable_1.8-8           glue_1.8.1
    [79] xml2_1.6.0             pROC_1.19.1            jsonlite_2.1.0
    [82] R6_2.6.1               fs_2.1.0              
