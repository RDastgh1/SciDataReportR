# Plot ANOVA Relationships Matrix

Compare each continuous outcome across levels of each categorical
variable. Use ANOVA by default, ANCOVA for covariate-adjusted
comparisons, or `Parametric = FALSE` for unadjusted Kruskal–Wallis
tests.

## Usage

``` r
PlotAnovaRelationshipsMatrix(
  data,
  CatVars,
  ContVars,
  covariates = NULL,
  Relabel = TRUE,
  Parametric = TRUE,
  Ordinal = NULL,
  min_n = 4,
  eps = 1e-08,
  Data = lifecycle::deprecated(),
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  IncludeTrendSymbol = FALSE,
  Covariates = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "ByRole"
)
```

## Arguments

- data:

  The data frame containing the variables of interest.

- CatVars:

  Character vector of categorical variable names.

- ContVars:

  Character vector of continuous variable names.

- covariates:

  Optional character vector of covariate names for ANCOVA analysis.

- Relabel:

  Logical indicating whether to relabel variables with their labels
  (default is TRUE).

- Parametric:

  Logical indicating whether to use parametric (ANOVA) or non-parametric
  (Kruskal-Wallis) tests (default is TRUE).

- Ordinal:

  Set to TRUE to include ordered factors or FALSE to exclude them.

- min_n:

  Minimum number of complete observations required for a tested
  relationship.

- eps:

  Skip comparisons with an outcome SD at or below this tolerance.
  Parametric fits also require a finite residual sum of squares above
  the tolerance.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- fdr_scope:

  Use `"matrix"` for all displayed group effects, `"per_outcome"` across
  `CatVars` within one continuous outcome, or `"per_predictor"` across
  `ContVars` within one categorical variable. Covariate terms are
  excluded.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- Covariates:

  **Deprecated** (since 19.15.0). Use `covariates` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

- TreatOrdinalAs:

  Keep groups in `CatVars` and use ordered level ranks in `ContVars`.
  Options are `"ByRole"`, `"Exclude"`. Supply only one ordinal option.

## Value

`fit$Unadjusted` and `fit$FDRCorrected` each contain `$plot` and
`$PvalTable`. Use `fit$FDRCorrected$plot` for BH-adjusted results.
`fit$p` and `fit$p_fdr` are aliases for the two lists. Use `fit$Results`
for numerical results and `fit$Metadata` for analysis settings.

## Details

ANOVA compares group means and assumes independent observations,
approximately normal residuals and similar residual variances across
groups. Kruskal-Wallis compares ranks. Differences in spread or shape
can affect the test. Interpret it as a location shift only when the
distributions have similar shapes.

For Kruskal-Wallis, `eta2_H` is `(H - k + 1) / (n - k)` using complete
observations for each pair. Covariate adjustment requires
`Parametric = TRUE`.

Rows follow `ContVars` from top to bottom. For ANOVA, color shows
generalized eta squared on a fixed 0 to 1 square-root scale.
Kruskal-Wallis plots use the selected p-value for color. Shapes and
sizes match
[`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md).
At the default cutoff, diamonds combine the three- and four-star tiers
(p \<= 0.001). The tables retain both tiers.

Categorical input safeguards apply to `CatVars`. Numeric columns are
converted locally to factors, with a warning, only when all observed
values are finite whole-number codes and there are at most 10 distinct
non-missing values. Other numeric inputs error: explicitly convert the
column to a factor first if categorical treatment is intended (for
example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values
alone do not establish categorical meaning. Factors, character columns,
and logical columns are accepted; more than 10 observed categories warn
and continue. Entirely missing columns produce unavailable statistical
requests; unsupported types error. Caller data are unchanged, and
existing restrictions on the required number of groups still apply.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## Reading the plot

- **Rows** show continuous outcomes.

- **Columns** show categorical grouping variables.

- **Color** shows the effect size when available, otherwise the p-value.

- **Shape and size** indicate the significance category. Check the
  subtitle for the adjustment used.

- **Missing cells**. A comparison can be skipped if too few complete
  observations remain, only one group remains or the outcome has no
  variation.

## References

Group comparisons use
[`rstatix::anova_test()`](https://rpkgs.datanovia.com/rstatix/reference/anova_test.html)
or
[`rstatix::kruskal_test()`](https://rpkgs.datanovia.com/rstatix/reference/kruskal_test.html).

Kassambara A (2026). rstatix: Pipe-Friendly Framework for Basic
Statistical Tests. R package version 1.1.0.
[doi:10.32614/CRAN.package.rstatix](https://doi.org/10.32614/CRAN.package.rstatix)

## See also

[`PlotChiSqCovar()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotChiSqCovar.md),
[`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md)

## Examples

``` r
library(dplyr)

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

fit$Results %>% dplyr::select(Outcome, Predictor, PValue, PValueFDR)
#> # A tibble: 16 × 4
#>    Outcome     Predictor   PValue PValueFDR
#>    <chr>       <chr>        <dbl>     <dbl>
#>  1 Adiponectin Diagnosis 7.04e- 2  1.41e- 1
#>  2 Adiponectin sex       5.52e- 1  5.52e- 1
#>  3 Calbindin   Diagnosis 7.22e- 2  7.22e- 2
#>  4 Calbindin   sex       5.62e- 4  1.12e- 3
#>  5 Cortisol    Diagnosis 4.76e- 4  9.52e- 4
#>  6 Cortisol    sex       9.62e- 1  9.62e- 1
#>  7 Ferritin    Diagnosis 4.54e- 2  4.54e- 2
#>  8 Ferritin    sex       3.90e- 3  7.80e- 3
#>  9 Fibrinogen  Diagnosis 7.10e- 6  7.10e- 6
#> 10 Fibrinogen  sex       4.90e- 7  9.80e- 7
#> 11 Insulin     Diagnosis 3.24e- 1  3.24e- 1
#> 12 Insulin     sex       3.31e- 4  6.62e- 4
#> 13 Leptin      Diagnosis 1.15e- 1  1.15e- 1
#> 14 Leptin      sex       1.36e-21  2.72e-21
#> 15 MMP7        Diagnosis 1.14e- 5  2.28e- 5
#> 16 MMP7        sex       2.63e- 2  2.63e- 2
```
