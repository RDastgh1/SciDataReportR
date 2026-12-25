# Comparing continuous and categorical variables with PlotMiningMatrix()

Which biomarkers vary with age? Do any of the same biomarkers differ by
diagnosis? Use
[`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md)
to review both questions in one figure.

## 1 Load packages

``` r

library(SciDataReportR)
library(dplyr)
library(plotly)
```

## 2 Load example data

``` r

data("SampleData")
data("SampleVariableTypes")
```

> **Note**
>
> The examples use `SampleData` and its codebook `SampleVariableTypes`.
> Apply the missing codes and attach the variable labels before testing.

``` r

df_Revalued <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
```

## 3 Which biomarkers vary with age, sex, diagnosis or genotype?

Use one row per biomarker and one column per clinical variable. This
gives 48 comparisons. Read across a row to see how the same biomarker
relates to each of the four variables.

``` r

vars_Biomarkers <- c(
  "Ab_42", "Calbindin", "Cortisol", "Insulin",
  "Adiponectin", "Leptin", "Fibrinogen", "MMP7",
  "MCP_1", "Resistin", "IL_6", "IL_8"
)
vars_Clinical <- c("age", "sex", "Diagnosis", "Genotype")
```

``` r

MiningObj <- PlotMiningMatrix(
  data = df_Revalued,
  predictor_vars = vars_Biomarkers,
  outcome_vars = vars_Clinical,
  fdr_scope = "matrix",
  PVar = "PValueFDR"
)
MiningObj$Unadjusted$plot
```

![](PlotMiningMatrix_files/figure-html/PlotTargetedMiningMatrix-1.png)

## 4 Reading the amyloid beta 42 row

Color shows the magnitude of the association. Shape and size show the
range of the adjusted p-value. To check the test and sample size for
each comparison, select amyloid beta 42 from the results.

``` r

df_Amyloid <- MiningObj$Results %>%
  filter(Predictor == "Ab_42") %>%
  select(Outcome, OutcomeLabel, Test, N, Estimate, PValue, PValueFDR)
df_Amyloid %>% select(-Outcome)
```

    # A tibble: 4 × 6
      OutcomeLabel Test            N   Estimate   PValue PValueFDR
      <chr>        <chr>       <dbl>      <dbl>    <dbl>     <dbl>
    1 Diagnosis    ANOVA         233 0.2        7.13e-13  1.71e-11
    2 Genotype     ANOVA         233 0.175      2.52e- 8  4.03e- 7
    3 Age          Correlation   226 0.0145     8.28e- 1  9.46e- 1
    4 Sex          ANOVA         233 0.00000853 9.65e- 1  9.93e- 1

Age and amyloid beta 42 were both available for 226 participants. The
absolute Pearson correlation was 0.01. For the direction of the
association, use
[PlotCorrelationsHeatmap()](https://rdastgh1.github.io/SciDataReportR/articles/PlotCorrelationsHeatmap.md).

The comparison by diagnosis included 233 participants. The ANOVA p-value
was 7.13e-13 before correction and 1.71e-11 after Benjamini-Hochberg
correction across the matrix. The ANOVA effect size and the absolute
correlation measure different things. Compare colors within the same
type of test.

Why does the raw p-value differ from [the comparison
table](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.md)?
Both use the same 233 participants. The one-way ANOVA here assumes equal
group variances. The default Welch test in
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
allows the variances to differ. Check the test before comparing the FDR
corrections.

If a cell is blank, check `MiningObj$Unadjusted$Missing` for pairs that
could not be tested.

## 5 Optional comparisons

### 5.1 What changes with fewer biomarkers?

Repeat the example from the help file with eight biomarkers and three
clinical variables. This changes which tests are included in the
correction.

``` r

MiningSubset <- PlotMiningMatrix(
  data = df_Revalued,
  predictor_vars = vars_Biomarkers[1:8],
  outcome_vars = vars_Clinical[1:3],
  fdr_scope = "matrix",
  PVar = "PValueFDR"
)
bind_rows(
  Smaller = MiningSubset$Results,
  Expanded = MiningObj$Results,
  .id = "Panel"
) %>%
  filter(Predictor == "Ab_42", Outcome == "Diagnosis") %>%
  select(Panel, N, PValue, PValueFDR)
```

    # A tibble: 2 × 4
      Panel        N   PValue PValueFDR
      <chr>    <dbl>    <dbl>     <dbl>
    1 Smaller    233 7.13e-13  8.55e-12
    2 Expanded   233 7.13e-13  1.71e-11

The participants and the raw p-value for this comparison stay the same.
The adjusted p-value depends on the other tests included in the panel.
Choose the set of comparisons before reviewing the results.

To display the raw p-values, set `PVar = "PValue"`. Both versions of the
plot are returned in `$Unadjusted$plot`. Here, unadjusted refers to
covariates. Listing a variable in `covariates` excludes it from the
axes. To compare amyloid beta 42 by diagnosis while adjusting for age,
use
[MakeComparisonTable()](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.md).

### 5.2 Which test is used for each pair?

| Pair | Default test | With `Parametric = FALSE` |
|----|----|----|
| Age and amyloid beta 42 | Pearson correlation | Spearman correlation |
| Diagnosis and amyloid beta 42 | One-way ANOVA | Kruskal-Wallis test |
| Diagnosis and sex | Chi-squared test | Chi-squared test |

To include pairs such as diagnosis and sex, pass all the variables to
`outcome_vars` and omit `predictor_vars`. Each pair is counted once for
matrix-wide correction.

### 5.3 Interactive exploration

Use `plotly` to zoom in on a larger matrix.

``` r

# Not evaluated in the shipped vignette to keep it lightweight - run interactively
ggplotly(
  MiningObj$Unadjusted$plot
)
```

## 6 Reproducibility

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
    [1] plotly_4.12.1         ggplot2_4.0.5         dplyr_1.2.1
    [4] SciDataReportR_23.0.0

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6           xfun_0.64              bayestestR_0.20.0
     [4] htmlwidgets_1.6.4      insight_1.8.0          rstatix_1.1.0
     [7] lattice_0.23-1         paletteer_1.7.1        vctrs_0.7.4
    [10] tools_4.6.2            generics_0.1.4         datawizard_1.5.0
    [13] sandwich_3.1-3         tibble_3.3.1           pkgconfig_2.0.3
    [16] Matrix_1.7-6           data.table_1.18.6.1    RColorBrewer_1.1-3
    [19] S7_1.0.1               RcppParallel_6.2.2     lifecycle_1.0.5
    [22] compiler_4.6.2         farver_2.1.2           codetools_0.2-20
    [25] snakecase_0.11.1       carData_3.0-6          htmltools_0.5.9
    [28] yaml_2.3.12            Formula_1.2-6          car_3.1-5
    [31] pillar_1.11.1          tidyr_1.3.2            MASS_7.3-66
    [34] statsExpressions_2.2.2 abind_1.4-8            multcomp_1.4-32
    [37] sjlabelled_1.2.0       tidyselect_1.2.1       digest_0.6.39
    [40] mvtnorm_1.5-0          gtsummary_2.7.0        purrr_1.3.0
    [43] rematch2_2.1.2         forcats_1.0.1          splines_4.6.2
    [46] ggstatsplot_1.1.4      labelled_2.16.1        fastmap_1.2.0
    [49] grid_4.6.2             cli_3.6.6              magrittr_2.0.5
    [52] utf8_1.2.6             dichromat_2.0-1        survival_3.8-13
    [55] broom_1.0.13           TH.data_1.1-5          withr_3.0.3
    [58] scales_1.4.0           backports_1.5.1        estimability_2.0.0
    [61] httr_1.4.9             rmarkdown_2.33         emmeans_2.0.5
    [64] otel_0.3.0             zoo_1.9-1              hms_1.1.4
    [67] coda_0.19-4.1          evaluate_1.0.5         knitr_1.53
    [70] haven_2.6.1            parameters_0.32.0      viridisLite_0.4.3
    [73] rstantools_2.7.1       rlang_1.3.0            xtable_1.8-8
    [76] glue_1.8.1             jsonlite_2.1.0         R6_2.6.1              
