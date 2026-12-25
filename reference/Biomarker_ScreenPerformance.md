# Screen biomarker performance across outcomes

Applies
[`Biomarker_EvaluatePerformance()`](https://rdastgh1.github.io/SciDataReportR/reference/Biomarker_EvaluatePerformance.md)
across many candidate biomarkers and one or more binary or continuous
outcomes. The function returns comparison tables and screening plots,
including an interactive-ready heatmap whose cells contain hover text.

## Usage

``` r
Biomarker_ScreenPerformance(
  data,
  outcome_vars,
  biomarker_vars,
  covariates = NULL,
  positive_level = NULL,
  outcome_type = c("auto", "binary", "continuous"),
  Validation = c("none", "bootstrap", "cross_validation"),
  BootstrapR = 500,
  CVFolds = 10,
  CIBootstrapR = 200,
  CILevel = 0.95,
  HeatmapMetric = "AdjustedAUC",
  seed = 23492L,
  Relabel = TRUE,
  codebook = NULL,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  PositiveLevel = lifecycle::deprecated(),
  OutcomeType = lifecycle::deprecated(),
  id_var = NULL,
  AnalysisSample = c("per_biomarker", "common")
)
```

## Arguments

- data:

  A data frame.

- outcome_vars:

  Character vector of outcome variable names.

- biomarker_vars:

  Character vector of biomarker variable names.

- covariates:

  Optional character vector of covariate variable names.

- positive_level:

  Optional positive level. Supply one value for all binary outcomes or a
  named character vector with names matching `outcome_vars`.

- outcome_type:

  One of `"auto"`, `"binary"`, or `"continuous"`, applied to all
  outcomes unless auto-detection is used.

- Validation:

  One of `"none"`, `"bootstrap"`, or `"cross_validation"`.

- BootstrapR:

  Number of bootstrap resamples for internal validation.

- CVFolds:

  Number of cross-validation folds.

- CIBootstrapR:

  Number of bootstrap resamples for performance confidence intervals.

- CILevel:

  Confidence level. Default is `0.95`.

- HeatmapMetric:

  For binary outcomes, `"AdjustedAUC"` shows the AUC of the adjusted
  model from `$PerformanceTable`. “Adjusted” refers to covariates. For
  validation estimates, inspect the individual objects in
  `$Evaluations`.

- seed:

  Random seed used for resampling.

- Relabel:

  Logical indicating whether labels should be used when available.

- codebook:

  Optional data frame with columns `Variable` and `Label`.

- cluster_rows, cluster_columns:

  Logical; cluster heatmap rows and columns.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

- TreatOrdinalAs:

  Compare ordered biomarkers as groups or use `"Continuous"` for their
  level ranks. Use `outcome_type = "continuous"` to analyze an ordered
  outcome by rank.

- PositiveLevel:

  Deprecated. Use `positive_level`.

- OutcomeType:

  Deprecated. Use `outcome_type`.

- id_var:

  Optional participant ID column. Visits from a participant stay
  together during validation and bootstrap resampling. See
  [`Biomarker_EvaluatePerformance()`](https://rdastgh1.github.io/SciDataReportR/reference/Biomarker_EvaluatePerformance.md)
  for how intervals are calculated.

- AnalysisSample:

  By default, `"per_biomarker"` uses all complete observations for each
  biomarker, outcome and covariates. Use `"common"` to compare
  biomarkers in the same participants. For each outcome, include rows
  with observed values for that outcome, every requested biomarker and
  all covariates. Exclude nonfinite numeric values. Missing measurements
  for other outcomes do not affect this comparison. Check the original
  row numbers in each evaluation's `Predictions$Row` and
  `Metadata$ExcludedRows`.

## Value

`Validation` combines the validation metrics across pairs. For fold or
bootstrap details, see `ValidationDetails` within each entry of
`Evaluations`. Check `$FailureTable` and the sample size for each
biomarker–outcome pair before comparing performance. Use
`$PerformanceTable` for model metrics, `$Plots$Heatmap` for the overview
and `$Evaluations` for individual fits. The result also includes
`$RegressionTable`, `$ThresholdTable`, `$AxisOrder`, `$Results` and
`$Metadata`.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

The ROC analysis for each biomarker uses `pROC`.

Robin X, Turck N, Hainard A, Tiberti N, Lisacek F, Sanchez J, Müller M
(2011). pROC: an open-source package for R and S+ to analyze and compare
ROC curves. BMC Bioinformatics, 12, 77.
[doi:10.1186/1471-2105-12-77](https://doi.org/10.1186/1471-2105-12-77)

## See also

[See full
example](https://rdastgh1.github.io/SciDataReportR/articles/BiomarkerPerformance.html)

[`Biomarker_EvaluatePerformance()`](https://rdastgh1.github.io/SciDataReportR/reference/Biomarker_EvaluatePerformance.md),
[`DiagnosticLR_CreateTable()`](https://rdastgh1.github.io/SciDataReportR/reference/DiagnosticLR_CreateTable.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
screen <- Biomarker_ScreenPerformance(
  df_All, outcome_vars = "Diagnosis", biomarker_vars = c("Ab_42", "tau"),
  covariates = "age", positive_level = "Impaired", AnalysisSample = "common",
  codebook = SampleVariableTypes
)
#> Diagnosis: treating "Impaired" as the positive outcome level.
screen$PerformanceTable[c("BiomarkerLabel", "N", "AdjustedAUC", "DeltaAUC")]
#> # A tibble: 2 × 4
#>   BiomarkerLabel      N AdjustedAUC DeltaAUC
#>   <chr>           <int>       <dbl>    <dbl>
#> 1 Amyloid beta 42   156       0.820    0.318
#> 2 Tau protein       156       0.783    0.281
screen$Plots$IncrementalAUC
```
