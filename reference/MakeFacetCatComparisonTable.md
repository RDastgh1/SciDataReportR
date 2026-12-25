# Compare groups across categorical variables

Create a separate
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
for each categorical facet and combine the tables side by side with
[`gtsummary::tbl_merge()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_merge.html).

## Usage

``` r
MakeFacetCatComparisonTable(
  data,
  FacetVariables,
  variables,
  covariates = NULL,
  value_digits = 2,
  p_digits = 3,
  AddEffectSize = FALSE,
  effect_size_digits = 2,
  AddPairwise = FALSE,
  PairwiseMethod = "bonferroni",
  Parametric = TRUE,
  ParametricDisplay = NULL,
  IncludeOverallN = FALSE,
  IncludeMissing = FALSE,
  suppress_warnings = FALSE,
  Referent = NULL,
  IncludeOverallStats = FALSE,
  ShowPositiveBinaryOnLabel = TRUE,
  CompFun = MakeComparisonTable,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  ...,
  DataFrame = lifecycle::deprecated(),
  Variables = lifecycle::deprecated(),
  Covariates = lifecycle::deprecated(),
  ValueDigits = lifecycle::deprecated(),
  pDigits = lifecycle::deprecated(),
  EffectSizeDigits = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue"
)
```

## Arguments

- data:

  A data frame containing all variables to be analyzed.

- FacetVariables:

  A character vector of variable names to facet by. The function
  automatically selects those that are categorical (`factor` or
  `character`).

- variables:

  Names of the measurements to compare (for example, `"Ab_42"`).

- covariates:

  Optional character vector of covariate names to adjust for.

- value_digits:

  Number of decimal digits to display for numeric values (default = 2).

- p_digits:

  Number of decimal digits to display for p-values (default = 3).

- AddEffectSize:

  Logical; if TRUE, include effect sizes (default = FALSE).

- effect_size_digits:

  Decimal digits for effect size values (default = 2).

- AddPairwise:

  Logical; if TRUE, include pairwise comparisons (default = FALSE).

- PairwiseMethod:

  Method for pairwise comparison p-value adjustment (default =
  "bonferroni").

- Parametric:

  Logical; if TRUE, use parametric tests (default = TRUE).

- ParametricDisplay:

  Optional vector specifying which statistics to display for parametric
  tests.

- IncludeOverallN:

  Logical; if TRUE, adds overall N to the table (default = FALSE).

- IncludeMissing:

  Logical; if TRUE, includes missing categories (default = FALSE).

- suppress_warnings:

  Logical; suppress internal warnings (default = FALSE).

- Referent:

  Optional string specifying the referent category for binary or
  categorical comparisons.

- IncludeOverallStats:

  Logical; if TRUE, adds overall descriptive statistics (default =
  FALSE).

- ShowPositiveBinaryOnLabel:

  Logical; if TRUE, labels binary variables with positive outcome
  (default = TRUE).

- CompFun:

  Comparison function to apply; defaults to `MakeComparisonTable`.

- Relabel:

  Logical; if TRUE (default), use attached variable labels.

- TreatOrdinalAs:

  How ordinal variables are treated in each table.

- ...:

  Additional arguments passed to the comparison function. With the
  default `CompFun`, `addQ = TRUE` adds BH/FDR q-values across main
  outcomes separately within each facet's table; pairwise p-values are
  unchanged.

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

- Covariates:

  **Deprecated** (since 19.15.0). Use `covariates` instead.

- ValueDigits:

  **Deprecated** (since 19.15.0). Use `value_digits` instead.

- pDigits:

  **Deprecated** (since 19.15.0). Use `p_digits` instead.

- EffectSizeDigits:

  **Deprecated** (since 19.15.0). Use `effect_size_digits` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

## Value

A `gtsummary` table created by merging each facet's
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
output side-by-side using
[`gtsummary::tbl_merge()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_merge.html).
Each facet variable is labeled with its own tab spanner header for
clarity.

## Details

Use `FacetVariables = c("Diagnosis", "sex")` to compare amyloid beta 42
across diagnoses in one block and across sex in another. Each comparison
uses the whole eligible sample. To test whether the association differs
by sex, fit an interaction.

Use
[`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)
for a coefficient per predictor,
[`MultivariableRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MultivariableRegressionTable.md)
to include predictors together, or
[`Survival_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/Survival_Analyze.md)
for time to an event with censoring.

Each grouping variable gets a separate set of columns. For example, use
`FacetVariables = c("Diagnosis", "sex")` to compare the same measures by
diagnosis and by sex.

Categorical input safeguards apply to retained factor/character
`FacetVariables`. Numeric columns are converted locally to factors, with
a warning, only when all observed values are finite whole-number codes
and there are at most 10 distinct non-missing values. Other numeric
inputs error: explicitly convert the column to a factor first if
categorical treatment is intended (for example,
`df_All$cohort <- factor(df_All$cohort)`). Few unique values alone do
not establish categorical meaning. Factors, character columns, and
logical columns are accepted; more than 10 observed categories warn and
continue. Entirely missing columns produce unavailable statistical
requests; unsupported types error. Caller data are unchanged, and
existing restrictions on the required number of groups still apply.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

Sjoberg D, Whiting K, Curry M, Lavery J, Larmarange J (2021).
Reproducible Summary Tables with the gtsummary Package. The R Journal,
13(1), 570-580.
[doi:10.32614/RJ-2021-053](https://doi.org/10.32614/RJ-2021-053)

## See also

[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
for a single grouping, and
[`MakeTable1()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeTable1.md)
for a plain descriptive table with no grouping at all.

## Examples

``` r
# \donttest{
data(SampleData)
data(SampleVariableTypes)

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

vars_Compare <- c("age", "AXL", "Adiponectin", "tau", "p_tau")

# The same five measures compared across two groupings at once
MakeFacetCatComparisonTable(
  data = df_All,
  FacetVariables = c("Diagnosis", "sex"),
  variables = vars_Compare
)


  
Comparison by Diagnosis (values: mean (SD)).

  

Characteristic
```
