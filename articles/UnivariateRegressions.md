# Reading one regression result

How much lower is amyloid beta 42 in the impaired group? Read one
estimate and its confidence interval, then check what changes when
matrix metalloproteinase 7 is included in the model.

## 1 Load packages

``` r

library(SciDataReportR)
library(dplyr)
```

## 2 Load example data

``` r

data("SampleData")
data("SampleVariableTypes")
```

> **Note**
>
> `SampleVariableTypes` supplies the labels and missing codes for
> `SampleData`.

``` r

df_Revalued <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
```

## 3 Define outcomes and predictors

``` r

vars_Outcomes <- c(
  "Calbindin",
  "Ab_42"
)

vars_Predictors <- c(
  "Diagnosis",
  "age",
  "sex",
  "Genotype"
)
```

## 4 Create regression tables

``` r

UniObj <- MakeUnivariateRegressionTable(
  data = df_Revalued,
  outcome_vars = vars_Outcomes,
  predictor_vars = vars_Predictors,
  return_models = TRUE
)
```

## 5 Read the table

``` r

UniObj$FormattedTable
```

[TABLE]

Find amyloid beta 42 and read the diagnosis row. Controls are the
reference group. The estimated difference is −1.53 (95% CI −1.92 to
−1.13) in the original units. The negative sign means the mean was lower
in the impaired group. There are 233 participants in this comparison.

Now read the age row. That estimate is the mean difference per year of
age in a separate model. It doesn’t adjust the diagnosis estimate for
age.

## 6 Detailed regression table

The larger table keeps the same wide outcome layout while exposing N,
estimate, standard error, confidence limits, and p-value separately.

``` r

UniObj$LargeTable
```

[TABLE]

Check `N` for each model. The age models exclude participants whose age
was missing.

## 7 Optional model comparisons

### 7.1 Including covariates

Here each model includes MMP7 and one predictor. For example, the age
model for amyloid beta 42 estimates the association with age at a given
MMP7 level.

``` r

UniObj_Covar <- MakeUnivariateRegressionTable(
  data = df_Revalued,
  outcome_vars = vars_Outcomes,
  predictor_vars = vars_Predictors,
  covariates = "MMP7"
)
```

``` r

UniObj_Covar$FormattedTable
```

[TABLE]

## 8 Standardized coefficients

When predictors are measured on different scales, standardized
coefficients can simplify interpretation.

``` r

UniObj_Std <- MakeUnivariateRegressionTable(
  data = df_Revalued,
  outcome_vars = vars_Outcomes,
  predictor_vars = vars_Predictors,
  standardize = TRUE
)
```

``` r

UniObj_Std$FormattedTable
```

[TABLE]

For age, the coefficient gives the estimated change in the biomarker in
standard deviations for each one standard deviation increase in age. For
diagnosis, read the estimate as a difference from the reference group.

## 9 Accessing model objects

The first call sets `return_models = TRUE`. The fitted models are stored
by outcome and then predictor. By default, fitted models are omitted.

``` r

names(
  UniObj$ModelSummaries
)
```

    [1] "Calbindin" "Ab_42"    

To inspect the calbindin model for diagnosis, use the two column names.

``` r

summary(
  UniObj$ModelSummaries$Calbindin$Diagnosis
)
```


    Call:
    stats::lm(formula = f, data = ModelData)

    Residuals:
         Min       1Q   Median       3Q      Max
    -12.1200  -2.5423  -0.1069   2.5431  12.4369

    Coefficients:
                      Estimate Std. Error t value Pr(>|t|)
    (Intercept)        21.9899     0.2687  81.826   <2e-16 ***
    DiagnosisImpaired   0.9363     0.5141   1.821   0.0695 .
    ---
    Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    Residual standard error: 4.181 on 331 degrees of freedom
    Multiple R-squared:  0.009922,  Adjusted R-squared:  0.006931
    F-statistic: 3.317 on 1 and 331 DF,  p-value: 0.06947

## 10 Creating a forest plot

A forest plot provides a compact visual summary of regression results.

``` r

ForestPlot <- PlotForestFromTable(
  UniObj
)

ForestPlot
```

![](UnivariateRegressions_files/figure-html/PlotEstimates-1.png)

Each point shows the estimate and the horizontal line shows the
confidence interval. For these linear models the reference line is zero.

## 11 Forest plot with covariate adjustment

The same visualization can be generated using adjusted models.

``` r

PlotForestFromTable(
  UniObj_Covar
)
```

![](UnivariateRegressions_files/figure-html/PlotAdjustedEstimates-1.png)

Check the estimates and confidence intervals before and after
adjustment. A change in the estimate can also reflect a difference in
the participants included in each model.

For logistic regression and multiple testing, see
[`vignette("MakeUnivariateRegressionTable", package = "SciDataReportR")`](https://rdastgh1.github.io/SciDataReportR/articles/MakeUnivariateRegressionTable.md).

## 12 Reproducibility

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
    [25] snakecase_0.11.1       carData_3.0-6          sass_0.5.0
    [28] htmltools_0.5.9        yaml_2.3.12            Formula_1.2-6
    [31] car_3.1-5              pillar_1.11.1          tidyr_1.3.2
    [34] MASS_7.3-66            statsExpressions_2.2.2 abind_1.4-8
    [37] multcomp_1.4-32        sjlabelled_1.2.0       tidyselect_1.2.1
    [40] digest_0.6.39          mvtnorm_1.5-0          gtsummary_2.7.0
    [43] purrr_1.3.0            rematch2_2.1.2         labeling_0.4.3
    [46] forcats_1.0.1          splines_4.6.2          ggstatsplot_1.1.4
    [49] labelled_2.16.1        fastmap_1.2.0          grid_4.6.2
    [52] cli_3.6.6              magrittr_2.0.5         dichromat_2.0-1
    [55] survival_3.8-13        broom_1.0.13           TH.data_1.1-5
    [58] withr_3.0.3            scales_1.4.0           backports_1.5.1
    [61] estimability_2.0.0     rmarkdown_2.33         emmeans_2.0.5
    [64] otel_0.3.0             zoo_1.9-1              hms_1.1.4
    [67] coda_0.19-4.1          evaluate_1.0.5         knitr_1.53
    [70] haven_2.6.1            parameters_0.32.0      rstantools_2.7.1
    [73] rlang_1.3.0            xtable_1.8-8           glue_1.8.1
    [76] xml2_1.6.0             jsonlite_2.1.0         R6_2.6.1
    [79] fs_2.1.0              
