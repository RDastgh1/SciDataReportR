# Univariate Regression Table

Fit one model per outcome–predictor pair, with the same optional
covariates in each model. Use this for screening. Use
[`MultivariableRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MultivariableRegressionTable.md)
to include the predictors together.

## Usage

``` r
MakeUnivariateRegressionTable(
  data,
  outcome_vars,
  predictor_vars,
  covariates = NULL,
  standardize = FALSE,
  Method = c("auto", "lm", "logistic"),
  LogisticExponentiate = TRUE,
  return_models = FALSE,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  IncludeTrendSymbol = FALSE,
  Data = lifecycle::deprecated(),
  OutcomeVars = lifecycle::deprecated(),
  PredictorVars = lifecycle::deprecated(),
  Covars = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue",
  group_var = NULL,
  include_pooled = TRUE,
  fdr_scope = c("none", "per_predictor", "per_outcome", "matrix"),
  standardization_sample = c("existing", "model_complete", "feature_observed"),
  Standardization = NULL,
  codebook = NULL,
  Standardize = lifecycle::deprecated(),
  ReturnModels = lifecycle::deprecated()
)
```

## Arguments

- data:

  Data frame containing the variables

- outcome_vars:

  Character vector of outcome variable names

- predictor_vars:

  Character vector of predictor variable names

- covariates:

  Character vector of covariate variable names (default: NULL)

- standardize:

  Logical indicating whether to standardize numeric variables (default:
  FALSE)

- Method:

  With `"auto"`, numeric outcomes use linear regression, including
  numeric 0/1 outcomes. Use a two-level factor or specify
  `Method = "logistic"` for a binary outcome. Check the event level
  before interpreting the estimate.

- LogisticExponentiate:

  Logical. If `TRUE`, logistic regression estimates are exponentiated
  and reported as odds ratios.

- return_models:

  Logical. If `TRUE`, return fitted model objects in `ModelSummaries`.
  Default is `FALSE` to keep large screening runs lighter.

- Relabel:

  Logical; if TRUE (default), display attached variable labels.

- TreatOrdinalAs:

  How ordinal outcomes and predictors are handled.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- OutcomeVars:

  **Deprecated** (since 19.15.0). Use `outcome_vars` instead.

- PredictorVars:

  **Deprecated** (since 19.15.0). Use `predictor_vars` instead.

- Covars:

  **Deprecated** (since 19.15.0). Use `covariates` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  The default `"PValue"` uses raw p-values. To highlight BH-adjusted
  results, set both `PVar = "PValueFDR"` and a correction scope such as
  `fdr_scope = "matrix"`. The default `fdr_scope = "none"` leaves BH
  values unavailable.

- group_var:

  Optional categorical stratification variable. Fits each observed level
  separately, excluding missing group values. Group is NA without
  stratification. The name "Pooled" is reserved.

- include_pooled:

  Include a pooled model adjusted for group_var (TRUE).

- fdr_scope:

  BH correction family: "none" (default, no adjustment), "per_predictor"
  (across outcomes), "per_outcome" (across predictors), or "matrix" (all
  tests). Each Group is corrected separately.

- standardization_sample:

  Which observations define scaling parameters: `"existing"` preserves
  the current behavior, `"model_complete"` uses the complete
  observations in each fitted model, and `"feature_observed"` uses
  available values for each variable in the current group. Logistic
  outcomes are never standardized. Scaling parameters and sample counts
  are returned in `Metadata$Scaling`. `Metadata$ModelDiagnostics`
  records failures, warnings, convergence, rank deficiency, sparse
  outcomes (fewer than five observations in an outcome category), and
  possible separation. The separation flag is a heuristic based on
  extreme fitted probabilities or fitting warnings; it does not prove or
  rule out separation.

- Standardization:

  Optional both, predictor or none. Overrides the default legacy flag.
  Binary outcomes remain unchanged. Odds ratio SE is on the log scale.

- codebook:

  Optional Variable, Label and Units columns.

- Standardize:

  Deprecated. Use `standardize`.

- ReturnModels:

  Deprecated. Use `return_models`.

## Value

A list containing:

- FormattedTable: A `gt` table with formatted regression results

- LargeTable: A `gt` table with unformatted regression results

- Results: A tidy data frame with one row per estimated term. Columns:
  `Outcome`, `OutcomeLabel`, `OutcomeFamily`, `EffectType`, `Predictor`,
  `PredictorLabel`, `Term`, `Level`, `TermLabel`, `N`, `Estimate`,
  `StdError`, `ConfLow`, `ConfHigh`, `PValue`, `Significant`, and
  `ReferenceValue`. Filter this data frame before passing it to
  [`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md).

- ModelSummaries: A list of fitted model objects when
  `return_models = TRUE`, otherwise `NULL`

- Metadata: Outcome families and analysis settings

## Details

For three outcomes and eight predictors, the function fits 24 models.
Each model uses complete cases for its outcome, predictor and
covariates. Check `N` before comparing estimates. Logistic models report
odds ratios by default. Set `LogisticExponentiate = FALSE` for log odds.

Complete or quasi-complete separation, rank deficiency and
non-convergence suppress inference. Numeric 0/1 outcomes remain linear
under automatic selection. Use a factor or explicitly request logistic
regression.

## Stratified scaling

With group_var and standardize = TRUE, numeric model variables use the
same pooled complete-case means and SDs in every group. Logistic
outcomes are not scaled. Metadata records pooled scaling, model
formulas, and group N.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

Linear models use [`stats::lm()`](https://rdrr.io/r/stats/lm.html) and
logistic models use [`stats::glm()`](https://rdrr.io/r/stats/glm.html).

R Core Team (2026). R: A Language and Environment for Statistical
Computing. R Foundation for Statistical Computing, Vienna, Austria.

## See also

[See full
example](https://rdastgh1.github.io/SciDataReportR/articles/MakeUnivariateRegressionTable.html)

[`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md)
to visualize `Results`,
[`MultivariableRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MultivariableRegressionTable.md)
for mutually adjusted models, and
[`ApplyFDRCorrection()`](https://rdastgh1.github.io/SciDataReportR/reference/ApplyFDRCorrection.md)
for multiple-comparison correction.

## Examples

``` r
library(dplyr)

data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

vars_Biomarkers <- c("AXL", "Adiponectin")
fit <- MakeUnivariateRegressionTable(
  data = df_All, outcome_vars = "Diagnosis",
  predictor_vars = vars_Biomarkers, covariates = "age",
  fdr_scope = "matrix", PVar = "PValueFDR"
)
fit$FormattedTable


  

```
