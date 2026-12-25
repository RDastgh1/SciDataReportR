# Forest Plots from Univariate Regression Tables

Which biomarkers differ by diagnosis, and how precise are the estimates?
Start with the fitted models from [the regression
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeUnivariateRegressionTable.md).
Pass the result directly to
[`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md)
to keep the labels and confidence limits from the table.

Each panel represents one outcome. The rows identify the predictors or
factor levels. Use `Flip = TRUE` to put the outcomes on the rows
instead.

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

## 3 Many outcomes and predictors

This is a common screening pattern: several outcomes tested against
several predictors.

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

Reg_Obj_Outcomes <- MakeUnivariateRegressionTable(
  data = df_Revalued,
  outcome_vars = vars_Outcomes,
  predictor_vars = vars_Predictors,
  standardize = TRUE
)
```

## 4 Default forest plot

The default plot keeps outcomes as facets and terms as rows.

``` r

PlotForestFromTable(Reg_Obj_Outcomes)
```

![](PlotForestFromTable_files/figure-html/PlotDefaultForest-1.png)

The dashed line is at zero. Find the age row and read across the four
outcomes. The points are standardized coefficients. The horizontal lines
show how precisely each model estimates the association. A wide interval
spanning zero can include both positive and negative effects.

## 5 Plot from the Results dataframe

The plot is drawn from `Reg_Obj_Outcomes$Results`, and you can pass that
dataframe (or any subset of it) directly. This makes it easy to plot
only the rows you care about.

``` r

Reg_Obj_Outcomes$Results %>%
  filter(Predictor == "Diagnosis") %>%
  PlotForestFromTable()
```

![](PlotForestFromTable_files/figure-html/PlotFilteredResults-1.png)

## 6 Flip outcomes and predictors

When there are many outcomes and a small predictor set, `Flip = TRUE` is
often easier to read.

``` r

PlotForestFromTable(
  Reg_Obj_Outcomes,
  Flip = TRUE
)
```

![](PlotForestFromTable_files/figure-html/PlotFlippedForest-1.png)

With `Flip = TRUE`, predictors or predictor levels become facets, and
outcomes become rows.

## 7 Many predictors, one outcome

For one outcome and many predictors, the default layout is usually
already compact.

``` r

Reg_Obj_Predictors <- MakeUnivariateRegressionTable(
  data = df_Revalued,
  outcome_vars = "Sortilin",
  predictor_vars = c("Diagnosis", "age", "Calbindin", "Ferritin", "MMP7"),
  standardize = TRUE
)
```

``` r

PlotForestFromTable(Reg_Obj_Predictors)
```

![](PlotForestFromTable_files/figure-html/PlotManyPredictors-1.png)

## 8 Labels

Forest plot facets and rows use labels inherited from
`SampleVariableTypes` through
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md).
If labels are missing, the plot falls back to the variable names.

``` r

Reg_Obj_Outcomes$Metadata$Outcomes
```

        Outcome               OutcomeLabel OutcomeFamily ReferenceLevel EventLevel
    1 Calbindin                  Calbindin        linear           <NA>       <NA>
    2  Ferritin                   Ferritin        linear           <NA>       <NA>
    3      MMP7 Matrix metalloproteinase 7        linear           <NA>       <NA>
    4  Sortilin                   Sortilin        linear           <NA>       <NA>

Categorical and dichotomous predictors are shown with the modeled level,
for example `Diagnosis : Impaired`.

## 9 Logistic models

[`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)
uses logistic regression automatically for two-level outcomes and
reports odds ratios by default.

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

``` r

Reg_Obj_Logistic$Metadata$Outcomes
```

        Outcome OutcomeLabel OutcomeFamily ReferenceLevel EventLevel
    1 Diagnosis    Diagnosis      logistic        Control   Impaired

``` r

PlotForestFromTable(Reg_Obj_Logistic)
```

![](PlotForestFromTable_files/figure-html/PlotLogisticForest-1.png)

The reference line for odds ratios is 1. Here the event is impairment.
For a one standard deviation increase in age the odds ratio was 0.93
(95% CI 0.73 to 1.18). Check `Metadata$Outcomes` before interpreting the
direction if the outcome levels have been recoded.

## 10 Reproducibility

``` r

# save.image("PlotForestFromTable_workspace.RData")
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
    [67] lpSolve_5.6.23         coda_0.19-4.1          evaluate_1.0.5
    [70] knitr_1.53             haven_2.6.1            parameters_0.32.0
    [73] rstantools_2.7.1       rlang_1.3.0            xtable_1.8-8
    [76] glue_1.8.1             xml2_1.6.0             jsonlite_2.1.0
    [79] R6_2.6.1               fs_2.1.0              
