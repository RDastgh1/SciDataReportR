# Interpreting feature sets across assays

Do participants with higher inflammatory marker scores have lower
amyloid beta 42? Each row in that analysis represents a participant. A
second question is whether inflammatory markers are overrepresented
among the proteins associated with amyloid beta 42. Now each protein
counts once.

``` r

library(SciDataReportR)
```

``` r

data(SampleData)
data(SampleVariableTypes)
```

> **Note**
>
> The measurements come from `SampleData`. The codebook is
> `SampleVariableTypes`.

``` r

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
sets <- list(
  Inflammation = c("IL_6", "IL_8", "MCP_1", "C_Reactive_Protein", "Fibrinogen"),
  Metabolism = c("Adiponectin", "Insulin", "Leptin", "Resistin", "Cortisol")
)
vars_Panel <- c(unlist(sets, use.names = FALSE), "Calbindin", "MMP7",
                "MMP10", "Sortilin", "Cystatin_C", "AXL")
df_Study <- df_All[complete.cases(df_All[c(vars_Panel, "Ab_42", "age")]), ]
```

These are illustrative groups of measurements. Use the same identifiers
in the feature sets and the data. This leaves 149 of 333 participants
with complete measurements so the scores and individual regressions use
the same participants. Amyloid beta 42 is the outcome and is excluded
from both sets.

## Compare predefined scores

``` r

scores <- FeatureSet_CreateScoreObject(df_Study, sets, variables = vars_Panel,
  methods = c("mean_z", "pca"), method_strategies = c(pca = "impute"))
models <- FeatureSet_AnalyzeOutcomes(scores$CombinedData, "Ab_42",
  scores$Codebook$Variable, models = list(Unadjusted = NULL, Adjusted = "age"),
  Standardization = "predictor", fdr_scope = "per_outcome")
models$Results[, c("Model", "Predictor", "Estimate", "N", "PValueFDR")]
```

    # A tibble: 8 × 5
      Model      Predictor           Estimate     N PValueFDR
      <chr>      <chr>                  <dbl> <int>     <dbl>
    1 Unadjusted Inflammation_mean_z  -0.0576   149     0.896
    2 Unadjusted Inflammation_pca     -0.0171   149     0.896
    3 Unadjusted Metabolism_mean_z     0.0370   149     0.896
    4 Unadjusted Metabolism_pca       -0.0454   149     0.896
    5 Adjusted   Inflammation_mean_z  -0.0536   149     0.925
    6 Adjusted   Inflammation_pca     -0.0124   149     0.925
    7 Adjusted   Metabolism_mean_z     0.0401   149     0.925
    8 Adjusted   Metabolism_pca       -0.0446   149     0.925

``` r

head(scores$CombinedData[c("Ab_42", scores$Codebook$Variable)])
```

           Ab_42 Inflammation_mean_z Inflammation_pca Metabolism_mean_z
    2  11.015759         -0.14711161       -0.5933941         0.2762594
    3  12.302271         -0.04974493       -0.3914148        -0.5022121
    6  11.226711          0.19146646        0.2777743         0.2944039
    7  14.257867         -0.41326650       -0.9090795        -0.6715346
    10 10.529540         -0.63148018       -1.2372816         0.2384649
    11  9.764051         -0.40974278       -0.7972905         0.2897094
       Metabolism_pca
    2       0.6398837
    3      -0.7104485
    6       0.6879650
    7      -1.2351757
    10      0.4172964
    11      0.6480451

The score columns are already in `scores$CombinedData`. Each estimate is
the difference in amyloid beta 42 per standard deviation of the score.
Read the sign alongside the loadings for a PCA score. Choose a fixed
measured background for ssGSEA, including variables outside the sets.
Inspect coverage before comparing scoring methods.

## Test feature groups

``` r

screen <- MakeUnivariateRegressionTable(
  df_Study, outcome_vars = "Ab_42", predictor_vars = vars_Panel,
  Standardization = "predictor", standardization_sample = "model_complete",
  fdr_scope = "per_outcome"
)
df_Stats <- screen$Results
df_Stats$Variable <- df_Stats$Predictor
vars_Tested <- df_Stats$Variable[is.finite(df_Stats$PValue)]
vars_Selected <- df_Stats$Variable[which(df_Stats$PValue < .05)]
ora <- FeatureSet_AnalyzeORA(sets, vars_Selected, background = vars_Tested)
PCA <- PCA_CreateObject(df_Study, variables = vars_Panel, rotate = "varimax")
signature <- FeatureSet_AnnotateSignatures(PCA, collections = sets)
evidence <- CreateFeatureEvidenceObj(df_Stats, ora = ora,
  signatures = list(PCA = signature))
evidence$EvidenceTable[, c("Variable", "Estimate", "FDR", "TestStatus")]
```

    # A tibble: 16 × 4
       Variable           Estimate    FDR TestStatus
       <chr>                 <dbl>  <dbl> <chr>
     1 IL_6                0.0297  0.875  Nonsignificant
     2 IL_8               -0.0706  0.751  Nonsignificant
     3 MCP_1              -0.378   0.0265 Significant
     4 C_Reactive_Protein  0.323   0.0503 Nonsignificant
     5 Fibrinogen         -0.0732  0.751  Nonsignificant
     6 Adiponectin        -0.135   0.483  Nonsignificant
     7 Insulin             0.312   0.0515 Nonsignificant
     8 Leptin              0.169   0.369  Nonsignificant
     9 Resistin           -0.00386 0.976  Nonsignificant
    10 Cortisol           -0.245   0.135  Nonsignificant
    11 Calbindin           0.0348  0.875  Nonsignificant
    12 MMP7                0.0666  0.751  Nonsignificant
    13 MMP10              -0.332   0.0503 Nonsignificant
    14 Sortilin            0.164   0.369  Nonsignificant
    15 Cystatin_C          0.424   0.0151 Significant
    16 AXL                 0.253   0.135  Nonsignificant

Each protein enters a separate model. The estimate gives the difference
in amyloid beta 42 per SD of that protein among participants with both
measurements. The screen uses a raw p-value below 0.05 for selection.
Check `PValueFDR` across the full panel before interpreting individual
associations. Include every successfully tested feature in the ORA
background. Grey WGCNA features stay in the background when using
`WGCNA_ComputeModuleFeatureSetEnrichment(wgcna_obj, sets)`. View
suggested labels alongside contributors and overlap before assigning
biological names.

## Optional analysis using gene set enrichment

Rank all 16 proteins by their correlation with amyloid beta 42. Positive
values put proteins associated with higher amyloid beta 42 at the top of
the ranking. Use all proteins, including those with large p-values. Each
set has only five members, so lower the minimum from 10 to 5.

``` r

if (requireNamespace("fgsea", quietly = TRUE)) {
  ranks <- vapply(df_Study[vars_Panel], function(x) cor(x, df_Study$Ab_42), numeric(1))
  ranked <- FeatureSet_AnalyzeGSEA(sets, ranks, algorithm = "simple",
    n_perm = 1000, seed = 42, min_size = 5)

  ranked$Results[, c("Term", "NES", "FDR")]
}
```

    # A tibble: 2 × 3
      Term            NES   FDR
      <chr>         <dbl> <dbl>
    1 Inflammation -0.878 0.966
    2 Metabolism    0.533 0.966

A positive normalized enrichment score (NES) means the set tends to fall
near the top of the ranking. A negative NES places it toward the bottom.
Here the ranking uses unadjusted correlations. The age-adjusted models
above answer a different question.

``` r

if (requireNamespace("DT", quietly = TRUE) && exists("ranked")) {
  df_display <- ranked$Results
  df_display$Source <- factor(df_display$Source)
  FreezeTableHeader(df_display, filters = TRUE, height = "400px", digits = 3)
}
```

Leading-edge scores selected using an outcome remain exploratory in the
same cohort. Agreement across methods is descriptive.

## Scoring a panel for new participants

A follow-up file may be missing a measurement that was available at
baseline. Remove one interleukin 6 measurement from a copy of the data
and check how much of the inflammatory panel is still available.

``` r

panel <- FeatureSet_CreateScoreObject(
  df_Study, list(Inflammation = sets$Inflammation),
  methods = "mean_z", codebook = SampleVariableTypes
)
df_FollowUp <- df_Study
df_FollowUp$IL_6[1] <- NA_real_
follow_up <- FeatureSet_ProjectScores(panel, df_FollowUp)
follow_up$Plots$Completeness
```

![Coverage of the inflammatory panel after removing one interleukin 6
measurement.](FeatureSetInterpretation_files/figure-html/ProjectPanel-1.png)

Check the fraction of measured proteins for each participant. If some
are missing, two participants can have scores based on different subsets
of proteins.

## Optional analysis of larger networks

To illustrate the effect of changing the network settings, simulate
three groups of correlated measurements. This makes it possible to
compare partitions without assuming that the 16 proteins above form
modules.

``` r

set.seed(12)
df_Network <- data.frame(study_id = seq_len(80))
for (i in 1:3) {
  shared <- rnorm(80, sd = 3)
  for (j in 1:20) {
    df_Network[[paste0("Module", i, "_", j)]] <- shared + rnorm(80)
  }
}
vars_Features <- setdiff(names(df_Network), "study_id")
df_Settings <- expand.grid(soft_power = c(6, 8), deep_split = c(2, 3))
network <- WGCNA_CreateObject(
  df_Network, vars_Features, sample_id = "study_id",
  soft_power = 6, min_module_size = 5,
  AssessResolution = TRUE, ResolutionSettings = df_Settings
)
network$Resolution$Summary
head(network$EigengeneData)
```

Compare the number of modules and their membership across settings.
Agreement across settings in the same sample does not establish that the
modules will replicate in another cohort.

## Check whether the original sets share proteins

``` r

df_Members <- data.frame(
  Set = rep(names(sets), lengths(sets)), Member = unlist(sets, use.names = FALSE)
)
overlap <- Pathway_CalculateOverlap(df_Members, "Set", "Member", cluster_cutoff = .3)
overlap$nodes
```

    # A tibble: 2 × 6
      Pathway      SetSize Cluster Representative Shared    Unique
      <chr>          <int>   <int> <chr>          <list>    <list>
    1 Inflammation       5       1 Inflammation   <chr [5]> <chr [5]>
    2 Metabolism         5       2 Metabolism     <chr [5]> <chr [5]>

The two predefined groups share no members. For overlapping sets, review
shared members before interpreting two enrichment results as independent
findings.

## Reproducibility

``` r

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
     [1] ggstatsplot_1.1.4      tidyselect_1.2.1       sjlabelled_1.2.0
     [4] psych_2.6.9            dplyr_1.2.1            farver_2.1.2
     [7] statsExpressions_2.2.2 S7_1.0.1               fastmap_1.2.0
    [10] TH.data_1.1-5          bayestestR_0.20.0      labelled_2.16.1
    [13] digest_0.6.39          estimability_2.0.0     lifecycle_1.0.5
    [16] survival_3.8-13        magrittr_2.0.5         compiler_4.6.2
    [19] sass_0.5.0             rlang_1.3.0            tools_4.6.2
    [22] utf8_1.2.6             yaml_2.3.12            gt_1.4.0
    [25] data.table_1.18.6.1    knitr_1.53             labeling_0.4.3
    [28] htmlwidgets_1.6.4      mnormt_2.1.2           xml2_1.6.0
    [31] RColorBrewer_1.1-3     multcomp_1.4-32        abind_1.4-8
    [34] BiocParallel_1.46.0    withr_3.0.3            purrr_1.3.0
    [37] grid_4.6.2             datawizard_1.5.0       xtable_1.8-8
    [40] gtsummary_2.7.0        paletteer_1.7.1        ggplot2_4.0.5
    [43] emmeans_2.0.5          scales_1.4.0           MASS_7.3-66
    [46] dichromat_2.0-1        insight_1.8.0          cli_3.6.6
    [49] mvtnorm_1.5-0          rmarkdown_2.33         generics_0.1.4
    [52] otel_0.3.0             RcppParallel_6.2.2     parameters_0.32.0
    [55] cachem_1.1.0           splines_4.6.2          parallel_4.6.2
    [58] vctrs_0.7.4            Matrix_1.7-6           sandwich_3.1-3
    [61] jsonlite_2.1.0         carData_3.0-6          car_3.1-5
    [64] hms_1.1.4              rstatix_1.1.0          Formula_1.2-6
    [67] crosstalk_1.2.2        jquerylib_0.1.4        tidyr_1.3.2
    [70] glue_1.8.1             rematch2_2.1.2         codetools_0.2-20
    [73] DT_0.34.0              cowplot_1.2.0          gtable_0.3.6
    [76] tibble_3.3.1           pillar_1.11.1          htmltools_0.5.9
    [79] fgsea_1.38.0           R6_2.6.1               evaluate_1.0.5
    [82] lattice_0.23-1         haven_2.6.1            backports_1.5.1
    [85] broom_1.0.13           snakecase_0.11.1       bslib_0.12.0
    [88] rstantools_2.7.1       fastmatch_1.1-8        Rcpp_1.1.2
    [91] coda_0.19-4.1          nlme_3.1-173           xfun_0.64
    [94] fs_2.1.0               zoo_1.9-1              forcats_1.0.1
    [97] pkgconfig_2.0.3       

``` r

# save.image()
```
