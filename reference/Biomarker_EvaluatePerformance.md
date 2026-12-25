# Evaluate biomarker performance

Evaluate one biomarker against a binary or continuous outcome. For a
binary outcome, specify which level is positive. Include covariates to
compare the biomarker model with a covariate-only model and a combined
model.

## Usage

``` r
Biomarker_EvaluatePerformance(
  data,
  outcome_var,
  biomarker_var,
  covariates = NULL,
  positive_level = NULL,
  outcome_type = c("auto", "binary", "continuous"),
  ThresholdMethod = c("youden", "sensitivity", "specificity", "custom"),
  ThresholdValue = NULL,
  RawThresholdValue = NULL,
  ProbabilityThresholdValue = NULL,
  Validation = c("none", "bootstrap", "cross_validation"),
  BootstrapR = 500,
  CVFolds = 10,
  CIBootstrapR = 500,
  CILevel = 0.95,
  CalibrationGroups = 10,
  seed = 23492L,
  Relabel = TRUE,
  codebook = NULL,
  verbose = TRUE,
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  raw_direction = c("higher", "lower"),
  PositiveLevel = lifecycle::deprecated(),
  OutcomeType = lifecycle::deprecated(),
  Verbose = lifecycle::deprecated(),
  id_var = NULL
)
```

## Arguments

- data:

  A data frame.

- outcome_var:

  One outcome variable name.

- biomarker_var:

  One biomarker variable name.

- covariates:

  Optional covariate variable names.

- positive_level:

  Positive binary outcome level, or `NULL` to use the second observed
  level.

- outcome_type:

  One of `"auto"`, `"binary"`, or `"continuous"`.

- ThresholdMethod:

  One of `"youden"`, `"sensitivity"`, `"specificity"`, or `"custom"`.

- ThresholdValue:

  Minimum sensitivity or specificity. The cutoff maximizes the other
  measure among observed ROC points meeting the target. An infinite
  cutoff indicates that no sample tested positive.

- RawThresholdValue:

  Custom raw-biomarker threshold.

- ProbabilityThresholdValue:

  Custom predicted-probability threshold.

- Validation:

  Defaults to `"none"`. Use `"cross_validation"` for out-of-fold
  predictions or `"bootstrap"` for optimism estimates. Inspect
  `$Validation` separately from `$PerformanceTable`.

- BootstrapR:

  Number of bootstrap optimism-correction resamples.

- CVFolds:

  Number of cross-validation folds.

- CIBootstrapR:

  Number of bootstrap confidence-interval resamples.

- CILevel:

  Confidence level.

- CalibrationGroups:

  Maximum number of calibration groups. Participants with the same
  predicted probability stay together, so groups may differ in size.

- seed:

  Random seed.

- Relabel:

  Use codebook labels, then label attributes, for presentation.

- codebook:

  Optional data frame with `Variable` and `Label`.

- verbose:

  Print positive-level information.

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

- raw_direction:

  For numeric biomarkers, classify values at or above the cutoff
  (`"higher"`) or at or below it (`"lower"`) as positive. Model
  probabilities always use the higher direction.

- PositiveLevel:

  Deprecated. Use `positive_level`.

- OutcomeType:

  Deprecated. Use `outcome_type`.

- Verbose:

  Deprecated. Use `verbose`.

- id_var:

  Optional participant ID column. All visits from a participant stay
  together in a fold or bootstrap sample. IDs cannot be missing. If
  omitted, rows are sampled independently.

## Value

Start with `$Metadata$ModelStatus` and `$PerformanceTable`.
`$Predictions` contains predictions from models fitted to the analysis
sample. Review `$Validation` and `$ValidationPredictions` for resampling
output. For binary outcomes, distinguish `$RawBiomarkerThreshold` in
assay units from probability cutoffs in `$ThresholdTable`. The object
also includes `$Models`, `$RegressionTable`, `$ROCData`,
`$CalibrationData`, `$Plots` and `$Results`.

## Repeated visits and validation

For example, use `id_var = "PatientID"` if a participant provided
samples at baseline and follow-up. Both samples are held out together.
Performance still summarizes observations, so people with more visits
contribute more rows. With repeated IDs, AUC and other bootstrapped
performance intervals resample participants. Threshold intervals and
model coefficients use the original row-level calculations and do not
account for within-person correlation.

Check `ValidationDetails` for each fold or bootstrap sample. A
participant with a new factor level cannot be scored by that training
model. Partial cross-validation results use only available predictions.
Bootstrap correction requires at least 10 usable replicates per metric.
An unreliable full model receives no validated estimate.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

ROC curves, AUC estimates and their confidence intervals use `pROC`.

Robin X, Turck N, Hainard A, Tiberti N, Lisacek F, Sanchez J, Müller M
(2011). pROC: an open-source package for R and S+ to analyze and compare
ROC curves. BMC Bioinformatics, 12, 77.
[doi:10.1186/1471-2105-12-77](https://doi.org/10.1186/1471-2105-12-77)

## See also

[See full
example](https://rdastgh1.github.io/SciDataReportR/articles/BiomarkerPerformance.html)

[`Biomarker_ScreenPerformance()`](https://rdastgh1.github.io/SciDataReportR/reference/Biomarker_ScreenPerformance.md),
[`DiagnosticLR_CreateTable()`](https://rdastgh1.github.io/SciDataReportR/reference/DiagnosticLR_CreateTable.md)

## Examples

``` r
if (FALSE) Biomarker_EvaluatePerformance(df, "DiseaseCohort", "NfL", c("Age", "Sex")) # \dontrun{}
```
