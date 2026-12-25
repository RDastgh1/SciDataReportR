# Exploring associations with PlotCorrelationsHeatmap()

Which biomarkers are correlated with one another? How much do those
correlations change after adjusting for age? Use the same panel for both
analyses and check how many participants contribute to each estimate.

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

``` r

df_Revalued <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
```

## 3 Select biomarkers

``` r

vars_Biomarkers <- c("AXL", "Calbindin", "Ferritin", "Adiponectin",
                     "MMP7", "MMP10", "tau", "p_tau")
```

## 4 Correlations among biomarkers

Supply `predictor_vars` alone to put the same variables on both axes.

``` r

CorrObj <- PlotCorrelationsHeatmap(
  data = df_Revalued,
  predictor_vars = vars_Biomarkers
)

CorrObj$FDRCorrected$plot
```

![Correlations among eight biomarkers across all
participants.](PlotCorrelationsHeatmap_files/figure-html/CorrelateBiomarkers-1.png)

Follow the tau row to phosphorylated tau. How many people had both
measurements, and how precisely is the correlation estimated?

``` r

df_Pair <- df_Revalued %>% filter(complete.cases(tau, p_tau))
nrow(df_Pair)
```

    [1] 233

``` r

cor.test(df_Pair$tau, df_Pair$p_tau)
```


        Pearson's product-moment correlation

    data:  df_Pair$tau and df_Pair$p_tau
    t = 34.27, df = 231, p-value < 2.2e-16
    alternative hypothesis: true correlation is not equal to 0
    95 percent confidence interval:
     0.8901981 0.9330368
    sample estimates:
          cor
    0.9141339 

The Pearson correlation is 0.91 (95% CI 0.89 to 0.93) in 233
participants. The interval and p-value from
[`cor.test()`](https://rdrr.io/r/stats/cor.test.html) describe this pair
alone. The stars in the matrix account for the other pairs. Adding age
as a covariate changes the correlation being estimated. Adjusting the
p-values for multiple comparisons leaves the correlations unchanged.

## 5 Split correlation plot by sex

Each cell shows the same pair of biomarkers in females and males. Read
the two triangles separately. A star in only one triangle does not
establish that the correlations differ. Use
[`PlotCorrelationComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationComparisons.md)
to test that difference.

``` r

fit <- PlotSplitCorrelationHeatmap(
  data = df_Revalued, predictor_vars = vars_Biomarkers,
  split_var = "sex", split_levels = c("Female", "Male")
)
fit$FDRCorrected$plot
```

![Correlations for females and males shown in opposite triangles of the
same
matrix.](PlotCorrelationsHeatmap_files/figure-html/SplitBySex-1.png)

## 6 Differences in correlations by sex

Subtract the correlation in females from the correlation in males. For
example, if the correlations are 0.2 in females and 0.6 in males, the
difference is +0.4. A negative difference means the correlation is lower
in males, which can also mean it is more negative.

The observed differences range from −0.12 to +0.19. The color scale
covers −0.25 to +0.25 so those differences are visible. An outline
indicates a change in sign. Check the stars separately for statistical
significance.

``` r

differences <- PlotCorrelationComparisons(
  df_Revalued, predictor_vars = vars_Biomarkers, group_var = "sex",
  reference_group = "Female", comparison_group = "Male", triangle = "upper",
  color_limits = c(-0.25, 0.25)
)
```

``` r

differences$FDRCorrected$plot
```

![Differences in correlations for males minus females with FDR-adjusted
significance.](PlotCorrelationsHeatmap_files/figure-html/DifferencePlot-1.png)

``` r

add_delta_r_and_stars(differences, star_from = "fdr")
```

![Each cell gives the correlation in males minus the correlation in
females.](PlotCorrelationsHeatmap_files/figure-html/DifferenceLabels-1.png)

## 7 Correlations between biomarkers and clinical variables

Use continuous variables for this comparison. To include diagnosis and
sex alongside age, see [Comparing different variable
types](https://rdastgh1.github.io/SciDataReportR/articles/PlotMiningMatrix.md).

Use `outcome_vars` to put age and insulin in the columns and leave the
biomarkers in the rows.

``` r

vars_Clinical <- c(
  "age",
  "Insulin"
)
```

``` r

CorrObj_Clinical <- PlotCorrelationsHeatmap(
  data = df_Revalued,
  predictor_vars = vars_Biomarkers,
  outcome_vars = vars_Clinical
)

CorrObj_Clinical$Unadjusted$plot
```

![Correlations of the eight biomarkers with age and
insulin.](PlotCorrelationsHeatmap_files/figure-html/CorrelateClinicalVariables-1.png)

## 8 Pearson versus Spearman correlations

Pearson correlation measures the strength of a linear relationship.
Spearman correlation uses the ranks and can capture a monotonic
relationship that curves. Kendall’s tau measures agreement in the
ordering of pairs. Kendall’s tau is available for unadjusted analyses
only.

### 8.1 Pearson correlations

``` r

PearsonObj <- PlotCorrelationsHeatmap(
  data = df_Revalued,
  predictor_vars = vars_Biomarkers,
  method = "pearson"
)

PearsonObj$Unadjusted$plot
```

![Linear associations among eight
biomarkers.](PlotCorrelationsHeatmap_files/figure-html/PearsonCorrelations-1.png)

### 8.2 Spearman correlations

``` r

SpearmanObj <- PlotCorrelationsHeatmap(
  data = df_Revalued,
  predictor_vars = vars_Biomarkers,
  method = "spearman"
)

SpearmanObj$Unadjusted$plot
```

![Rank correlations for the same eight
biomarkers.](PlotCorrelationsHeatmap_files/figure-html/SpearmanCorrelations-1.png)

## 9 Unadjusted versus FDR-corrected significance

[`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md)
automatically computes both unadjusted and FDR-corrected p-values.

### 9.1 Unadjusted significance

``` r

CorrObj$Unadjusted$plot
```

![Matrix with stars based on unadjusted
p-values.](PlotCorrelationsHeatmap_files/figure-html/RawSignificance-1.png)

### 9.2 FDR-corrected significance

``` r

CorrObj$FDRCorrected$plot
```

![Matrix with stars based on BH-adjusted
p-values.](PlotCorrelationsHeatmap_files/figure-html/AdjustedSignificance-1.png)

The default Benjamini-Hochberg correction includes each distinct
testable pair once. The coefficients stay the same. The symbols reflect
the adjusted p-values. See
[`vignette("fdr-correction", package = "SciDataReportR")`](https://rdastgh1.github.io/SciDataReportR/articles/fdr-correction.md).

## 10 Adding correlation coefficients and significance stars

The default heatmaps display significance stars. Additional annotations
can be added using
[`add_r_and_stars()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnnotations.md).

### 10.1 Raw p-values

``` r

add_r_and_stars(
  CorrObj,
  star_from = "raw"
)
```

![Correlation coefficients and raw significance
levels.](PlotCorrelationsHeatmap_files/figure-html/LabelRawCorrelations-1.png)

### 10.2 FDR-corrected p-values

``` r

add_r_and_stars(
  CorrObj,
  star_from = "fdr"
)
```

![Correlation coefficients and adjusted significance
levels.](PlotCorrelationsHeatmap_files/figure-html/LabelAdjustedCorrelations-1.png)

## 11 Adjusting for covariates

Partial correlations can be estimated by specifying one or more
covariates.

The example below adjusts all correlations for age.

``` r

CorrObj_AgeAdjusted <- PlotCorrelationsHeatmap(
  data = df_Revalued,
  predictor_vars = vars_Biomarkers,
  covariates = "age"
)

CorrObj_AgeAdjusted$FDRCorrected$plot
```

![Partial correlations between biomarkers after adjusting for
age.](PlotCorrelationsHeatmap_files/figure-html/AdjustForAge-1.png)

For each pair, the Pearson analysis uses participants with both
measurements and a recorded age. It correlates the residuals after
fitting each biomarker as a function of age. A difference from the
unadjusted correlation can also reflect a change in the sample.

## 12 Interactive heatmaps

Heatmaps can be converted into interactive visualizations using plotly.

``` r

# Not evaluated in the shipped vignette to keep it lightweight - run interactively
ggplotly(
  CorrObj$FDRCorrected$plot
)
```

Interactive plots allow users to:

- Hover over cells to inspect values
- Zoom into regions of interest
- Explore large correlation matrices

## 13 Investigating significant correlations

Significant correlations can be examined individually using
[`PlotSigCorrelations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSigCorrelations.md).

``` r

SigPlots <- PlotSigCorrelations(
  data = df_Revalued,
  CorrelationHeatmapObject = CorrObj,
  PVar = "PValueFDR"
)
```

Here `PVar = "PValueFDR"` selects pairs with an adjusted p-value below
0.05.

``` r

length(SigPlots)
```

These plots can be combined into a single figure.

``` r

AssemblePlots(
  SigPlots,
  LegendPosition = "none",
  ncol = 3
)
```

> These
> [`PlotSigCorrelations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSigCorrelations.md)
> /
> [`AssemblePlots()`](https://rdastgh1.github.io/SciDataReportR/reference/AssemblePlots.md)
> chunks are shown but not executed when the vignette is built, because
> the underlying `ggstatsplot` scatterplots require graphics fonts that
> are not available on all systems. Run them interactively to reproduce
> the figures.

## 14 Accessing correlation results

Check the coefficient and the number of complete observations together.

### 14.1 Correlations and sample sizes

``` r

head(CorrObj$Unadjusted$r)
```

                       AXL   Calbindin  Ferritin Adiponectin        MMP7     MMP10
    AXL                 NA  0.52216065 0.5653655  0.08057868  0.14869241 0.3022935
    Calbindin   0.52216065          NA 0.4583562  0.01718580 -0.02312424 0.1680769
    Ferritin    0.56536546  0.45835621        NA  0.10879947  0.15786447 0.2789080
    Adiponectin 0.08057868  0.01718580 0.1087995          NA  0.30420057 0.2692407
    MMP7        0.14869241 -0.02312424 0.1578645  0.30420057          NA 0.5129789
    MMP10       0.30229351  0.16807693 0.2789080  0.26924069  0.51297885        NA
                      tau     p_tau
    AXL         0.5959527 0.6148058
    Calbindin   0.5304349 0.5135319
    Ferritin    0.4692338 0.4709036
    Adiponectin 0.1044483 0.1354913
    MMP7        0.1651092 0.1639022
    MMP10       0.4485710 0.3997275

``` r

head(CorrObj$Unadjusted$npairs)
```

                AXL Calbindin Ferritin Adiponectin MMP7 MMP10 tau p_tau
    AXL          NA       333      333         333  333   333 233   333
    Calbindin   333        NA      333         333  333   333 233   333
    Ferritin    333       333       NA         333  333   333 233   333
    Adiponectin 333       333      333          NA  333   333 233   333
    MMP7        333       333      333         333   NA   333 233   333
    MMP10       333       333      333         333  333    NA 233   333

``` r

head(CorrObj_AgeAdjusted$Unadjusted$npairs)
```

                AXL Calbindin Ferritin Adiponectin MMP7 MMP10 tau p_tau
    AXL          NA       322      322         322  322   322 223   322
    Calbindin   322        NA      322         322  322   322 223   322
    Ferritin    322       322       NA         322  322   322 223   322
    Adiponectin 322       322      322          NA  322   322 223   322
    MMP7        322       322      322         322   NA   322 223   322
    MMP10       322       322      322         322  322    NA 223   322

### 14.2 FDR-corrected results

``` r

head(
  CorrObj$FDRCorrected$p
)
```

                         AXL    Calbindin     Ferritin  Adiponectin         MMP7
    AXL                   NA 7.655023e-24 1.496718e-28 1.532459e-01 8.748954e-03
    Calbindin   7.655023e-24           NA 3.293777e-18 7.546946e-01 6.991276e-01
    Ferritin    1.496718e-28 3.293777e-18           NA 5.515380e-02 5.426858e-03
    Adiponectin 1.532459e-01 7.546946e-01 5.515380e-02           NA 2.939077e-08
    MMP7        8.748954e-03 6.991276e-01 5.426858e-03 2.939077e-08           NA
    MMP10       3.407018e-08 3.247087e-03 4.021159e-07 1.009531e-06 3.815771e-23
                       MMP10          tau        p_tau
    AXL         3.407018e-08 3.815771e-23 7.427959e-35
    Calbindin   3.247087e-03 7.320403e-18 3.815771e-23
    Ferritin    4.021159e-07 8.614120e-14 3.080132e-19
    Adiponectin 1.009531e-06 1.252266e-01 1.623784e-02
    MMP7        3.815771e-23 1.476405e-02 3.978642e-03
    MMP10                 NA 1.332082e-12 8.432531e-14

For a mix of categorical and continuous variables, see
[`vignette("PlotMiningMatrix", package = "SciDataReportR")`](https://rdastgh1.github.io/SciDataReportR/articles/PlotMiningMatrix.md).

## 15 Reproducibility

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
    [43] rematch2_2.1.2         labeling_0.4.3         forcats_1.0.1
    [46] splines_4.6.2          ggstatsplot_1.1.4      labelled_2.16.1
    [49] fastmap_1.2.0          grid_4.6.2             cli_3.6.6
    [52] magrittr_2.0.5         dichromat_2.0-1        survival_3.8-13
    [55] broom_1.0.13           TH.data_1.1-5          withr_3.0.3
    [58] scales_1.4.0           backports_1.5.1        estimability_2.0.0
    [61] httr_1.4.9             rmarkdown_2.33         emmeans_2.0.5
    [64] otel_0.3.0             zoo_1.9-1              hms_1.1.4
    [67] coda_0.19-4.1          evaluate_1.0.5         knitr_1.53
    [70] haven_2.6.1            parameters_0.32.0      viridisLite_0.4.3
    [73] rstantools_2.7.1       rlang_1.3.0            xtable_1.8-8
    [76] glue_1.8.1             jsonlite_2.1.0         R6_2.6.1              
