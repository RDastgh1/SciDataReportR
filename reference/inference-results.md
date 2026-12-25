# Reading Results and Metadata

This help topic describes the fields shared by several functions. Use
`x$Results` for estimates and tests and `x$Metadata` for model settings,
reference levels and adjustment methods. Plots and tables retain their
usual print methods.

## Arguments

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

## Diagnostics

Use `x$Diagnostics` to inspect one analysis. For a comparison the rows
are groups and outcomes, for a regression they describe models, and for
a score object they count the rows scored for each variable. The table
keeps its original columns. Use `x$Diagnostics$Coverage` for a plain
table. `x$Diagnostics$Overview` reports input rows, participants when
known, and the number of rows excluded from all outcomes. A participant
can contribute to one outcome and have another outcome missing. Do not
sum exclusions across outcomes. `x$Diagnostics$ExcludedRows` gives the
original positions.

Use `$Tests`, `$Adjustment`, `$Failures` and `$ModelWarnings` on the
diagnostics table for the available model details. These describe the
original fit. A missing field means the analysis did not record it. For
[`NormativeTScore_Apply()`](https://rdastgh1.github.io/SciDataReportR/reference/NormativeTScore_Apply.md)
use `attr(x, "Diagnostics")` on the returned data frame. For
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md),
`diagnostics = FALSE` skips the table.

## Significance thresholds

An explicit `Pthresh` overrides `Alpha`, `FDRAlpha`, `label_q` or
`adjusted_significance_threshold`. For pairwise plots, see the
individual function for the interaction between `star_p` and `PVar`.

## Results

Standard columns are `Outcome`, `Predictor`, `OutcomeLabel`,
`PredictorLabel`, `Group`, `Term`, `Estimate`, `ConfLow`, `ConfHigh`,
`PValue`, `PValueFDR`, and `N`. Labels come from the supplied codebook
or attached variable labels. Additional columns include `TermLabel`,
`EffectType`, `ReferenceValue`, `Significant`, `Status`, and `Reason`,
plus function-specific statistics. Unsupported quantities are typed
missing values, not fabricated estimates. Diagnostic likelihood ratios
retain legitimate zero and infinite estimates. Failed requested
relationships remain visible with unavailable estimates and a reason.
Empty requests return the same column schema with zero rows.

A legacy unadjusted correlation fallback is unavailable as an adjusted
estimate: `FallbackEstimate` and `FallbackPValue` retain that
alternative, while legacy matrices and plots remain accessible and the
failed adjustment is recorded explicitly.

## Metadata

`Function`, `PackageVersion`, `Call`, and `Arguments` identify the
resolved analysis. `FormulaTemplate`, `Models`, `ReferenceLevels`, and
`Standardization` describe formulas, engines, reference/comparison
levels, and actual scaling values. `FDRFamily` describes correction
membership in words. `ModelCounts` counts primary analyses independently
of coefficient rows; auxiliary fits are recorded separately. `Failed`
identifies unavailable requests and their reasons. Existing metadata
fields are preserved.

## Compatibility

Standardization and statistical methods retain their existing
interpretation. Legacy reporting columns keep their original scales and
names. Canonical estimates and confidence limits use the same scale,
with reference value one for ratios and zero for signed differences.
`PlotForestFromTable(x$Results)` can display supported interval
estimates. Missing intervals do not imply a precise estimate. FDR
calculation remains available independently of the default raw-p
significance decision.

## See also

[`ApplyFDRCorrection()`](https://rdastgh1.github.io/SciDataReportR/reference/ApplyFDRCorrection.md),
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)

## Examples

``` r
comparison <- MakeComparisonTable(iris, "Species", "Sepal.Length")
comparison$Diagnostics$Overview
#>   InputRows Participants ExcludedRows
#> 1       150           NA            0
comparison$Diagnostics$Coverage
#> # A tibble: 3 × 15
#>   Outcome      OutcomeLabel Group      Total Complete Excluded MissingOutcome
#>   <chr>        <chr>        <chr>      <int>    <int>    <int>          <int>
#> 1 Sepal.Length Sepal.Length setosa        50       50        0              0
#> 2 Sepal.Length Sepal.Length versicolor    50       50        0              0
#> 3 Sepal.Length Sepal.Length virginica     50       50        0              0
#> # ℹ 8 more variables: ExcludedFraction <dbl>, SD <dbl>, Skewness <dbl>,
#> #   ExtremeCount <dbl>, MinCell <dbl>, MinExpected <dbl>, MaxGroupR2 <dbl>,
#> #   Flags <chr>

set.seed(42)
df_Example <- data.frame(outcome = rnorm(40), predictor = rnorm(40))
analysis <- MakeUnivariateRegressionTable(df_Example, "outcome", "predictor")
analysis$Results
#> # A tibble: 1 × 28
#>   Status Reason Outcome OutcomeLabel OutcomeFamily EffectType Predictor
#>   <chr>  <chr>  <chr>   <chr>        <chr>         <chr>      <chr>    
#> 1 ok     NA     outcome outcome      linear        Estimate   predictor
#> # ℹ 21 more variables: PredictorLabel <chr>, Term <chr>, Level <chr>,
#> #   TermLabel <chr>, N <int>, Estimate <dbl>, Standardization <chr>,
#> #   ExplicitScale <lgl>, PredictorSD <dbl>, OutcomeSD <dbl>,
#> #   PredictorCenter <dbl>, OutcomeCenter <dbl>, EffectScale <chr>,
#> #   StdError <dbl>, ConfLow <dbl>, ConfHigh <dbl>, PValue <dbl>,
#> #   Significant <lgl>, ReferenceValue <dbl>, PValueFDR <dbl>, Group <chr>
analysis$Metadata$Models
#> # A tibble: 1 × 9
#>   Outcome Predictor Group Status Reason Partial ModelID Formula           Engine
#>   <chr>   <chr>     <chr> <chr>  <chr>  <lgl>   <chr>   <chr>             <chr> 
#> 1 outcome predictor NA    ok     NA     FALSE   model_1 outcome ~ predic… stats…
```
