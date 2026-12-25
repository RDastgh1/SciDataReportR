# Multivariable regression table

Fit each outcome with all selected predictors and covariates together.
Use the compact table for reporting and the coefficient table to inspect
individual factor contrasts.

## Usage

``` r
MultivariableRegressionTable(
  data,
  outcome_vars,
  predictor_vars,
  covariates = NULL,
  standardize = TRUE,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  FDR = TRUE,
  FDRAlpha = 0.05,
  IncludeTrendSymbol = FALSE,
  Method = c("lm", "ridge", "lasso", "elasticnet"),
  CVFolds = 10,
  Lambda = c("lambda.min", "lambda.1se"),
  seed = 23492L,
  MissingDataStrategy = c("complete_cases", "drop_sparse_impute", "impute",
    "drop_sparse_complete_cases"),
  MaxMissingPredictor = 0.3,
  ImputeMethod = c("median_mode"),
  MinCompleteCases = NULL,
  outcome_modes = "auto",
  reference_levels = NULL,
  binary_subsets = NULL,
  Data = lifecycle::deprecated(),
  OutcomeVars = lifecycle::deprecated(),
  PredictorVars = lifecycle::deprecated(),
  Covars = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue",
  Standardize = lifecycle::deprecated(),
  id_var = NULL
)
```

## Arguments

- data:

  Data frame containing outcomes, predictors, and covariates.

- outcome_vars:

  Character vector of outcome variable names.

- predictor_vars:

  Character vector of predictor variable names.

- covariates:

  Optional character vector of covariate variable names. Covariates are
  treated as mandatory adjustments: for penalized methods (`"ridge"`,
  `"lasso"`, `"elasticnet"`) they are exempted from the penalty
  (`penalty.factor = 0`), so they are never shrunk or selected out of
  the model.

- standardize:

  Defaults to `TRUE`. Set `standardize = FALSE` to report effects in the
  original continuous-variable units. Check the coefficient scale and
  reference levels before interpreting the model.

- Relabel:

  Logical. If `TRUE`, use variable labels from `sjlabelled` when
  available.

- TreatOrdinalAs:

  How ordinal outcomes and predictors are handled.

- FDR:

  Logical. If `TRUE`, calculate FDR-adjusted p-values for ordinary
  regression terms. BH covers all estimable non-intercept coefficients
  across outcomes, including covariates. Compact tables show the first
  coefficient per predictor (`Coefficient`), not a joint factor test.
  See `Results` for all contrasts.

- FDRAlpha:

  Legacy significance-threshold alias, retained in metadata. An
  explicitly supplied `Pthresh` takes precedence; `PVar` selects the
  p-value source.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- Method:

  Regression method. One of `"lm"`, `"ridge"`, `"lasso"`, or
  `"elasticnet"`.

- CVFolds:

  Number of cross-validation folds for penalized models.

- Lambda:

  Lambda selection rule for penalized models. One of `"lambda.min"` or
  `"lambda.1se"`.

- seed:

  Random seed used for deterministic cross-validation folds.

- MissingDataStrategy:

  Default `"complete_cases"` retains requested terms and removes
  incomplete rows per outcome. Review exclusions for selection bias.
  `"drop_sparse_impute"` restores the previous default. Single
  imputation can bias adjusted effects and understates uncertainty in
  the missing values.

- MaxMissingPredictor:

  Maximum allowed missingness proportion for predictors and covariates
  before they are dropped by sparse-drop strategies. Default is `0.30`.

- ImputeMethod:

  Imputation method for predictor/covariate missingness. Currently
  `"median_mode"`: median for numeric variables and mode for factor,
  character, and logical variables.

- MinCompleteCases:

  Optional minimum number of modeling rows required after missing-data
  handling.

- outcome_modes:

  Multi-category outcome strategy. Supply a single `"auto"` or a named
  character vector whose values are `"auto"`, `"multinomial"`,
  `"ordinal"`, `"one_vs_rest"`, `"binary_subset"`, or `"skip"`. In
  automatic mode, ordered factors use proportional-odds regression and
  unordered factors use multinomial regression.

- reference_levels:

  Optional named character vector giving reference levels for
  categorical outcomes. Unspecified outcomes use their first retained
  factor level.

- binary_subsets:

  Optional named list. Each outcome assigned `"binary_subset"` must have
  exactly two level names here, ordered as reference then event.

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

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

- Standardize:

  Deprecated. Use `standardize`.

- id_var:

  Optional participant ID column. For penalized regression all visits
  from the same participant stay in one tuning fold. Check `Fold` in
  `Metadata$AnalysisSettings$Tuning` for the assignment in model row
  order. This changes fold assignment only. Imputation still precedes
  tuning.

## Value

`fit$Results` contains the coefficient-level results. `fit$LargeTable`
shows one coefficient per predictor and outcome contrast, including
covariates. Check `Coefficient` to see which factor contrast is
displayed. `fit$FormattedTable` reports predictors only.

For ordinary models, BH includes the estimable non-intercept
coefficients across outcomes, including covariates. Check
`$ModelSummary` and `$Diagnostics` for failed fits. The other components
are `$Models`, `$RegressionMatrix`, `$VariableImportanceMatrix`,
`$Predictions`, `$Multicollinearity`, `$Plots` and `$Metadata`.

## Details

With amyloid beta 42 as the outcome and age and diagnosis as predictors,
the age coefficient compares people with the same diagnosis.
[`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)
fits age and diagnosis in separate models unless you explicitly include
one as a covariate. Set `standardize` explicitly in both calls when
comparing coefficients.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

Unpenalized models use [`stats::lm()`](https://rdrr.io/r/stats/lm.html),
[`stats::glm()`](https://rdrr.io/r/stats/glm.html),
[`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html) or
[`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html). Penalized
models use `glmnet` or `ordinalNet`.

R Core Team (2026). R: A Language and Environment for Statistical
Computing. R Foundation for Statistical Computing, Vienna, Austria.

Venables WN, Ripley BD (2002). Modern Applied Statistics with S, Fourth
edition. Springer, New York. ISBN 0-387-95457-0.
[doi:10.1007/978-0-387-21706-2](https://doi.org/10.1007/978-0-387-21706-2)

Friedman J, Hastie T, Tibshirani R (2010). Regularization Paths for
Generalized Linear Models via Coordinate Descent. Journal of Statistical
Software, 33(1), 1-22.
[doi:10.18637/jss.v033.i01](https://doi.org/10.18637/jss.v033.i01)

Wurm MJ, Rathouz PJ, Hanlon BM (2021). Regularized Ordinal Regression
and the ordinalNet R Package. Journal of Statistical Software, 99(6),
1-42. [doi:10.18637/jss.v099.i06](https://doi.org/10.18637/jss.v099.i06)

## See also

[`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md),
[`PlotBetaProfile()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotBetaProfile.md),
[`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md)

## Examples

``` r
# \donttest{
data(SampleData)
data(SampleVariableTypes)

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

result <- MultivariableRegressionTable(
  df_All,
  outcome_vars = "AXL",
  predictor_vars = c("Adiponectin", "Alpha_1_Antitrypsin", "Alpha_2_Macroglobulin"),
  covariates = "age"
)

# Display every visualization available for this fitted model
for (plot_name in names(result$Plots)) {
  print(result$Plots[[plot_name]])
}







# Nominal outcome: each non-reference level versus the named reference.
df_Example <- df_All
df_Example$Race <- factor(rep(c("Asian", "Black", "White"), length.out = nrow(df_Example)))
nominal_result <- MultivariableRegressionTable(
  df_Example,
  outcome_vars = "Race",
  predictor_vars = c("Adiponectin", "Alpha_1_Antitrypsin"),
  Method = "lasso",
  reference_levels = c(Race = "White")
)

# Ordered outcome: one proportional-odds effect per predictor.
df_Example$Severity <- ordered(
  rep(c("Mild", "Moderate", "Severe"), length.out = nrow(df_Example)),
  levels = c("Mild", "Moderate", "Severe")
)
ordinal_result <- MultivariableRegressionTable(
  df_Example,
  outcome_vars = "Severity",
  predictor_vars = c("Adiponectin", "Alpha_1_Antitrypsin"),
  Method = "lm"
)
# }
```
