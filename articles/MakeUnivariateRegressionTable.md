# Screening continuous and binary outcomes

How does the outcome determine the model? First, fit separate linear
models for each biomarker. Then use diagnosis as the outcome and check
which group is the event.

For a shorter introduction to reading a regression table, see
[Interpreting individual
models](https://rdastgh1.github.io/SciDataReportR/articles/UnivariateRegressions.md).

## 1 Load packages

``` r

library(SciDataReportR)
library(dplyr)
```

## 2 Load example data

The examples use `SampleData` and `SampleVariableTypes`, then apply
labels and recoding with
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md).

``` r

data("SampleData")
data("SampleVariableTypes")

RevaluedObj <- RevalueData(
  SampleData,
  SampleVariableTypes
)

df_Revalued <- RevaluedObj$RevaluedData
```

## 3 Basic linear screening

This example screens several labelled biomarkers against two predictors.

``` r

vars_Outcomes <- c(
  "Calbindin",
  "Ferritin",
  "MMP7",
  "Sortilin"
)

vars_Predictors <- c(
  "Diagnosis",
  "age"
)
```

``` r

Reg_Obj_Un <- MakeUnivariateRegressionTable(
  data = df_Revalued,
  outcome_vars = vars_Outcomes,
  predictor_vars = vars_Predictors,
  return_models = TRUE,
  standardize = TRUE
)
```

## 4 Formatted and detailed tables

`FormattedTable` shows the estimate, 95% confidence interval and p-value
for each outcome. Stars and bold text indicate significance.

``` r

Reg_Obj_Un$FormattedTable
```

[TABLE]

`LargeTable` uses the same wide outcome layout but keeps N, estimate,
standard error, confidence limits, and p-value as separate columns for
QC.

``` r

head(Reg_Obj_Un$LargeTable, 4)
```

    $`_data`
    # A tibble: 2 × 25
      Variable       Outcome1_N Outcome1_Estimate Outcome1_StdError Outcome1_ConfLow
      <chr>               <int>             <dbl>             <dbl>            <dbl>
    1 Diagnosis : I…        333            0.223             0.123           -0.0179
    2 Age                   322            0.0517            0.0558          -0.0581
    # ℹ 20 more variables: Outcome1_ConfHigh <dbl>, Outcome1_PValue <dbl>,
    #   Outcome2_N <int>, Outcome2_Estimate <dbl>, Outcome2_StdError <dbl>,
    #   Outcome2_ConfLow <dbl>, Outcome2_ConfHigh <dbl>, Outcome2_PValue <dbl>,
    #   Outcome3_N <int>, Outcome3_Estimate <dbl>, Outcome3_StdError <dbl>,
    #   Outcome3_ConfLow <dbl>, Outcome3_ConfHigh <dbl>, Outcome3_PValue <dbl>,
    #   Outcome4_N <int>, Outcome4_Estimate <dbl>, Outcome4_StdError <dbl>,
    #   Outcome4_ConfLow <dbl>, Outcome4_ConfHigh <dbl>, Outcome4_PValue <dbl>

    $`_boxhead`
                     var    type column_label column_units column_pattern
    1           Variable    stub     Variable         <NA>           <NA>
    2         Outcome1_N default            N         <NA>           <NA>
    3  Outcome1_Estimate default     Estimate         <NA>           <NA>
    4  Outcome1_StdError default           SE         <NA>           <NA>
    5   Outcome1_ConfLow default   95% CI Low         <NA>           <NA>
    6  Outcome1_ConfHigh default  95% CI High         <NA>           <NA>
    7    Outcome1_PValue default      p-value         <NA>           <NA>
    8         Outcome2_N default            N         <NA>           <NA>
    9  Outcome2_Estimate default     Estimate         <NA>           <NA>
    10 Outcome2_StdError default           SE         <NA>           <NA>
    11  Outcome2_ConfLow default   95% CI Low         <NA>           <NA>
    12 Outcome2_ConfHigh default  95% CI High         <NA>           <NA>
    13   Outcome2_PValue default      p-value         <NA>           <NA>
    14        Outcome3_N default            N         <NA>           <NA>
    15 Outcome3_Estimate default     Estimate         <NA>           <NA>
    16 Outcome3_StdError default           SE         <NA>           <NA>
    17  Outcome3_ConfLow default   95% CI Low         <NA>           <NA>
    18 Outcome3_ConfHigh default  95% CI High         <NA>           <NA>
    19   Outcome3_PValue default      p-value         <NA>           <NA>
    20        Outcome4_N default            N         <NA>           <NA>
    21 Outcome4_Estimate default     Estimate         <NA>           <NA>
    22 Outcome4_StdError default           SE         <NA>           <NA>
    23  Outcome4_ConfLow default   95% CI Low         <NA>           <NA>
    24 Outcome4_ConfHigh default  95% CI High         <NA>           <NA>
    25   Outcome4_PValue default      p-value         <NA>           <NA>
       column_align column_width hidden_px
    1          left         NULL      NULL
    2         right         NULL      NULL
    3         right         NULL      NULL
    4         right         NULL      NULL
    5         right         NULL      NULL
    6         right         NULL      NULL
    7         right         NULL      NULL
    8         right         NULL      NULL
    9         right         NULL      NULL
    10        right         NULL      NULL
    11        right         NULL      NULL
    12        right         NULL      NULL
    13        right         NULL      NULL
    14        right         NULL      NULL
    15        right         NULL      NULL
    16        right         NULL      NULL
    17        right         NULL      NULL
    18        right         NULL      NULL
    19        right         NULL      NULL
    20        right         NULL      NULL
    21        right         NULL      NULL
    22        right         NULL      NULL
    23        right         NULL      NULL
    24        right         NULL      NULL
    25        right         NULL      NULL

    $`_stub_df`
      rownum_i               row_id group_id group_label indent built_group_label
    1        1 Diagnosis : Impaired     <NA>        NULL   <NA>              <NA>
    2        2                  Age     <NA>        NULL   <NA>              <NA>

    $`_row_groups`
    character(0)

## 5 Tidy results dataframe

`Results` holds the underlying numbers as a plain dataframe: one row per
estimated term, with the estimate, standard error, confidence interval,
p-value, and the labels used in the tables.

``` r

Reg_Obj_Un$Results %>%
  select(OutcomeLabel, PredictorLabel, Estimate, ConfLow, ConfHigh, PValue, N)
```

    # A tibble: 8 × 7
      OutcomeLabel            PredictorLabel Estimate ConfLow ConfHigh  PValue     N
      <chr>                   <chr>             <dbl>   <dbl>    <dbl>   <dbl> <int>
    1 Calbindin               Diagnosis        0.223  -0.0179   0.464  6.95e-2   333
    2 Calbindin               Age              0.0517 -0.0581   0.161  3.55e-1   322
    3 Ferritin                Diagnosis        0.259   0.0187   0.500  3.47e-2   333
    4 Ferritin                Age              0.0303 -0.0799   0.140  5.89e-1   322
    5 Matrix metalloproteina… Diagnosis        0.551   0.316    0.786  5.63e-6   333
    6 Matrix metalloproteina… Age             -0.0464 -0.156    0.0632 4.05e-1   322
    7 Sortilin                Diagnosis        0.420   0.182    0.658  5.91e-4   333
    8 Sortilin                Age              0.0668 -0.0433   0.177  2.34e-1   322

Because it is an ordinary dataframe, you can filter, sort, or export it
directly, and pass it (or a subset of it) straight to
[`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md).

``` r

Reg_Obj_Un$Results %>%
  filter(Significant) %>%
  arrange(PValue) %>%
  select(OutcomeLabel, PredictorLabel, Estimate, PValue, PValueFDR, N)
```

    # A tibble: 3 × 6
      OutcomeLabel               PredictorLabel Estimate     PValue PValueFDR     N
      <chr>                      <chr>             <dbl>      <dbl>     <dbl> <int>
    1 Matrix metalloproteinase 7 Diagnosis         0.551 0.00000563        NA   333
    2 Sortilin                   Diagnosis         0.420 0.000591          NA   333
    3 Ferritin                   Diagnosis         0.259 0.0347            NA   333

## 6 Covariate adjustment

Use `covariates` when each screen should adjust for the same covariates.

``` r

Reg_Obj_Un_Covar <- MakeUnivariateRegressionTable(
  data = df_Revalued,
  outcome_vars = vars_Outcomes,
  predictor_vars = vars_Predictors,
  covariates = "sex",
  standardize = TRUE
)

Reg_Obj_Un_Covar$FormattedTable
```

[TABLE]

## 7 Many predictors for one outcome

The same function also works when the question is one outcome against
many candidate predictors.

``` r

Reg_Obj_ManyPredictors <- MakeUnivariateRegressionTable(
  data = df_Revalued,
  outcome_vars = "Sortilin",
  predictor_vars = c("Diagnosis", "age", "Calbindin", "Ferritin", "MMP7"),
  return_models = TRUE,
  standardize = TRUE
)

Reg_Obj_ManyPredictors$FormattedTable
```

[TABLE]

## 8 Logistic outcomes

Binary outcomes use logistic regression automatically. By default,
estimates are exponentiated and shown as odds ratios.

``` r

Reg_Obj_Logistic <- MakeUnivariateRegressionTable(
  data = df_Revalued,
  outcome_vars = "Diagnosis",
  predictor_vars = c("age", "Calbindin", "Ferritin", "MMP7"),
  standardize = TRUE
)

Reg_Obj_Logistic$FormattedTable
```

[TABLE]

The event here is impairment and the reference group is controls. The
odds ratio for age is 0.93 (95% CI 0.73 to 1.18). With
`standardize = TRUE`, that’s for a one standard deviation increase in
age, about 13 years. The interval includes 1. Check the event and
reference levels before interpreting the direction.

``` r

Reg_Obj_Logistic$Metadata$Outcomes
```

        Outcome OutcomeLabel OutcomeFamily ReferenceLevel EventLevel
    1 Diagnosis    Diagnosis      logistic        Control   Impaired

## 9 Access fitted models

Set `return_models = TRUE` when fitting the models you want to inspect.
The first index in `ModelSummaries` is the outcome and the second is the
predictor. For example, the last line shows the regression of Sortilin
on ferritin.

``` r

names(Reg_Obj_Un$ModelSummaries)
```

    [1] "Calbindin" "Ferritin"  "MMP7"      "Sortilin" 

``` r

names(Reg_Obj_ManyPredictors$ModelSummaries$Sortilin)
```

    [1] "Diagnosis" "age"       "Calbindin" "Ferritin"  "MMP7"     

``` r

summary(Reg_Obj_ManyPredictors$ModelSummaries$Sortilin$Ferritin)
```


    Call:
    stats::lm(formula = f, data = ModelData)

    Residuals:
         Min       1Q   Median       3Q      Max
    -1.90775 -0.50046 -0.04898  0.50987  2.18216

    Coefficients:
                 Estimate Std. Error t value Pr(>|t|)
    (Intercept) 1.396e-17  4.318e-02    0.00        1
    Ferritin    6.173e-01  4.324e-02   14.28   <2e-16 ***
    ---
    Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    Residual standard error: 0.7879 on 331 degrees of freedom
    Multiple R-squared:  0.3811,    Adjusted R-squared:  0.3792
    F-statistic: 203.8 on 1 and 331 DF,  p-value: < 2.2e-16

## 10 Effect units and sensitivity analyses

For a continuous outcome, `"predictor"` keeps the outcome in its
original units. The coefficient describes a one-SD difference in the
predictor. `"both"` also scales the outcome. `"none"` uses the input
units. With a binary outcome, use logistic regression and check the
event level. A categorical volcano estimates a group contrast.

These examples use the same complete rows for each predictor’s scaling
and model fit. Adding a covariate can change those rows and the SD.
Inspect N and the scaling audit before interpreting changes. Choose
`"feature_observed"` to use all available measurements for each scaling
parameter.

``` r

vars_Screen <- c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                 "Adiponectin", "Leptin", "Fibrinogen", "MMP7")
FitScreen <- function(covariates = NULL) {
  MakeUnivariateRegressionTable(
    data = df_Revalued, outcome_vars = "age", predictor_vars = vars_Screen,
    covariates = covariates, Standardization = "predictor",
    standardization_sample = "model_complete", fdr_scope = "per_outcome",
    codebook = SampleVariableTypes
  )$Results
}

df_Models <- bind_rows(Unadjusted = FitScreen(), Adjusted = FitScreen("Diagnosis"),
                       .id = "Model")
stopifnot(!anyNA(df_Models$Predictor), !anyDuplicated(df_Models[c("Predictor", "Model")]),
          all(table(df_Models$Predictor, df_Models$Model) == 1),
          length(unique(df_Models$EffectScale)) == 1)
ggplot2::ggplot(df_Models, ggplot2::aes(Estimate, PredictorLabel)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = ConfLow, xmax = ConfHigh),
                         orientation = "y", width = 0.15) +
  ggplot2::geom_point() +
  ggplot2::facet_wrap(~ factor(Model, levels = c("Unadjusted", "Adjusted"))) +
  ggplot2::labs(x = "Age difference (years) per SD of the biomarker", y = NULL) +
  ggplot2::theme_bw()
```

![Age associations before and after adjustment for diagnosis for eight
biomarkers.](MakeUnivariateRegressionTable_files/figure-html/CompareScreeningModels-1.png)

Each row shows the same biomarker before and after adjustment for
diagnosis. The two intervals describe the separate estimates. To check
whether the sample changed, compare `N` in `df_Models`. Each table
supplies its own BH adjustment across the eight predictors. Check the
size of the shift and both intervals before interpreting a change in
direction.

``` r

volcano <- PlotVolcanoEffects(
  df_Revalued, vars_Outcomes, "age", covariates = "Diagnosis",
  Standardization = "predictor", codebook = SampleVariableTypes
)
PlotForestFromTable(volcano, top_n = 3)
```

![Three biomarker associations with age after accounting for
diagnosis.](MakeUnivariateRegressionTable_files/figure-html/PlotScreeningEstimates-1.png)

For an example using a group of biomarkers as a single predictor, see
[Scoring a biomarker
panel](https://rdastgh1.github.io/SciDataReportR/articles/FeatureSetInterpretation.md).

## 11 Partial regression

After adjusting for adiponectin, how does AXL vary with age? Each axis
shows the part of the measurement left after accounting for adiponectin.

``` r

result <- PlotPartialRegressionScatter(df_Revalued, IndepVar = "age",
  DepVar = "AXL", covariates = "Adiponectin")
result$plot
```

![AXL and age residuals after accounting for
adiponectin.](MakeUnivariateRegressionTable_files/figure-html/PartialRegression-1.png)

## 12 Reproducibility

``` r

# save.image("MakeUnivariateRegressionTable_workspace.RData")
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
    [25] snakecase_0.11.1       carData_3.0-6          sass_0.5.0
    [28] htmltools_0.5.9        yaml_2.3.12            Formula_1.2-6
    [31] car_3.1-5              pillar_1.11.1          tidyr_1.3.2
    [34] MASS_7.3-66            statsExpressions_2.2.2 abind_1.4-8
    [37] multcomp_1.4-32        nlme_3.1-173           sjlabelled_1.2.0
    [40] tidyselect_1.2.1       digest_0.6.39          mvtnorm_1.5-0
    [43] gtsummary_2.7.0        purrr_1.3.0            rematch2_2.1.2
    [46] labeling_0.4.3         forcats_1.0.1          splines_4.6.2
    [49] ggstatsplot_1.1.4      labelled_2.16.1        fastmap_1.2.0
    [52] grid_4.6.2             cli_3.6.6              magrittr_2.0.5
    [55] utf8_1.2.6             dichromat_2.0-1        survival_3.8-13
    [58] broom_1.0.13           TH.data_1.1-5          withr_3.0.3
    [61] scales_1.4.0           backports_1.5.1        estimability_2.0.0
    [64] rmarkdown_2.33         emmeans_2.0.5          otel_0.3.0
    [67] zoo_1.9-1              hms_1.1.4              lpSolve_5.6.23
    [70] coda_0.19-4.1          evaluate_1.0.5         knitr_1.53
    [73] haven_2.6.1            parameters_0.32.0      mgcv_1.9-4
    [76] rstantools_2.7.1       rlang_1.3.0            xtable_1.8-8
    [79] glue_1.8.1             xml2_1.6.0             jsonlite_2.1.0
    [82] R6_2.6.1               fs_2.1.0              
