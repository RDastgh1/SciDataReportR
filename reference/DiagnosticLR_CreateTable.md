# Calculate diagnostic likelihood ratios

Calculates diagnostic likelihood ratios for categorical diagnostic
results and binary outcomes. A likelihood ratio is the probability of a
result among outcome-positive participants divided by its probability
among outcome-negative participants; this is a diagnostic accuracy
measure, not a nested-model test.

## Usage

``` r
DiagnosticLR_CreateTable(
  data,
  outcome_vars,
  predictor_vars,
  positive_level = NULL,
  predictor_positive_level = NULL,
  stratify_by = NULL,
  confidence_level = 0.95,
  continuity_correction = NULL,
  Relabel = TRUE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

## Arguments

- data:

  A data frame.

- outcome_vars:

  Character vector of binary outcome variable names.

- predictor_vars:

  Character vector of categorical or binary diagnostic predictor names.

- positive_level:

  Optional outcome-positive level specification: `NULL`, one level for
  all outcomes, or a named vector keyed by outcome variable. Unspecified
  variables use their second observed level in factor order or sorted
  order for other inputs.

- predictor_positive_level:

  Optional positive-result specification for binary predictors: `NULL`,
  one level for all predictors, or a named vector.

- stratify_by:

  Optional character vector of variables defining strata.

- confidence_level:

  Confidence level for log-scale LR confidence intervals.

- continuity_correction:

  Optional positive value added to all four calculation cells only if a
  zero cell occurs. `NULL` preserves zero and infinite estimates.

- Relabel:

  Logical; use attached variable labels when available.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

## Value

A list containing `Results`, `BinarySummary`, compact and expanded `gt`
tables (`FormattedTable`, `LargeTable`, `BinaryFormattedTable`, and
`BinaryLargeTable`), and `Metadata`.

## Details

Binary predictors produce sensitivity, specificity, LR+, and LR-.
Predictors with more than two levels return one likelihood ratio for
each result level. Numeric predictors with more than two observed values
must be categorized first.

Categorical input safeguards apply to `predictor_vars` and
`stratify_by`. Numeric columns are converted locally to factors, with a
warning, only when all observed values are finite whole-number codes and
there are at most 10 distinct non-missing values. Other numeric inputs
error: explicitly convert the column to a factor first if categorical
treatment is intended (for example,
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

## See also

[`DiagnosticLR_PlotHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/DiagnosticLR_PlotHeatmap.md)
for matrix views and
[`DiagnosticLR_PlotForest()`](https://rdastgh1.github.io/SciDataReportR/reference/DiagnosticLR_PlotForest.md)
for estimate-and-interval views.

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_Labelled <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
lr <- DiagnosticLR_CreateTable(df_Labelled, "Diagnosis",
  c("sex", "Genotype"), positive_level = "Impaired")
#> Diagnosis: 'Impaired' treated as outcome-positive.
lr$FormattedTable


  


Diagnostic likelihood ratios
```
