# Choosing which tests to include in an FDR correction

A panel of four biomarkers and two clinical outcomes gives eight tests.
If you plan to report associations across the whole panel, adjust the
eight p-values together. If the outcomes address separate questions, you
may want to adjust the four p-values for each outcome separately. Decide
which tests belong together before reviewing the results.

``` r

library(SciDataReportR)
```

## How the adjustment works

[`ApplyFDRCorrection()`](https://rdastgh1.github.io/SciDataReportR/reference/ApplyFDRCorrection.md)
uses the Benjamini-Hochberg procedure by default. Start with a smaller
example to see how a missing test changes the correction. Two predictors
are each tested against three outcomes. Only one predictor has a p-value
for the third outcome.

``` r

pm <- matrix(
  c(0.005, 0.04, 0.03, 0.01, NA, 0.002),
  nrow = 2,
  dimnames = list(c("pred1", "pred2"), c("out1", "out2", "out3"))
)
pm
```

    ##        out1 out2  out3
    ## pred1 0.005 0.03    NA
    ## pred2 0.040 0.01 0.002

``` r

ApplyFDRCorrection(pm, fdr_scope = "matrix")
```

    ##         out1       out2 out3
    ## pred1 0.0125 0.03750000   NA
    ## pred2 0.0400 0.01666667 0.01

``` r

ApplyFDRCorrection(pm, fdr_scope = "per_outcome", outcome_margin = 2)
```

    ##       out1 out2  out3
    ## pred1 0.01 0.03    NA
    ## pred2 0.04 0.02 0.002

``` r

ApplyFDRCorrection(pm, fdr_scope = "per_predictor", outcome_margin = 2)
```

    ##       out1  out2  out3
    ## pred1 0.01 0.030    NA
    ## pred2 0.04 0.015 0.006

With `"matrix"`, all five available p-values are adjusted together. With
`"per_outcome"`, the only available p-value for `out3` stays at 0.002.
With `"per_predictor"`, it is adjusted along with the other two p-values
in the second row. The missing cell stays missing in each analysis.

## Compare biomarkers with age and insulin

Return to the four biomarkers and two outcomes. Does correcting within
each outcome change the answer for any of the eight tests?

``` r

data("SampleData")
data("SampleVariableTypes")
```

The examples use `SampleData` and its codebook `SampleVariableTypes`.
Recode the missing ages before estimating the correlations.

``` r

df_Revalued <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("AXL", "Calbindin", "Ferritin", "MMP7")
vars_Outcomes <- c("age", "Insulin")
```

``` r

panel <- PlotCorrelationsHeatmap(
  data = df_Revalued,
  predictor_vars = vars_Biomarkers,
  outcome_vars = vars_Outcomes,
  fdr_scope = "matrix"
)
by_outcome <- PlotCorrelationsHeatmap(
  data = df_Revalued,
  predictor_vars = vars_Biomarkers,
  outcome_vars = vars_Outcomes,
  fdr_scope = "per_outcome"
)
```

``` r

identical(panel$Unadjusted$p, by_outcome$Unadjusted$p)
```

    ## [1] TRUE

``` r

round(panel$FDRCorrected$p, 4)
```

    ##              age Insulin
    ## AXL       0.1379  0.0000
    ## Calbindin 0.4630  0.0341
    ## Ferritin  0.5890  0.0000
    ## MMP7      0.4630  0.0000

``` r

round(by_outcome$FDRCorrected$p, 4)
```

    ##              age Insulin
    ## AXL       0.3449   0.000
    ## Calbindin 0.5402   0.017
    ## Ferritin  0.5890   0.000
    ## MMP7      0.5402   0.000

The raw p-values stay the same. The adjusted value depends on the number
of tests and the other p-values in the same family. Adjusting within
each outcome can increase or decrease an individual adjusted p-value. It
controls the false discovery rate separately for each outcome.

For a square correlation matrix, the default matrix-wide correction
counts each distinct pair once and skips the diagonal. See
[`?ApplyFDRCorrection`](https://rdastgh1.github.io/SciDataReportR/reference/ApplyFDRCorrection.md)
for symmetric matrices and
[`?PlotCorrelationsHeatmap`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md)
for the axis order.

## Reproducibility
