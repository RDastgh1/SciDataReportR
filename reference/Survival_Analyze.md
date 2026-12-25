# Survival analysis with Cox regression or Kaplan-Meier curves

Use Cox regression to estimate hazard ratios for one predictor at a time
with optional covariates. Use Kaplan-Meier to estimate the probability
of remaining event-free over time, overall or by group.

## Usage

``` r
Survival_Analyze(
  data,
  time_var,
  event_vars,
  predictor_vars = NULL,
  covariates = NULL,
  design = NULL,
  reference_levels = NULL,
  standardize = FALSE,
  FDR = TRUE,
  FDRAlpha = 0.05,
  IncludeTrendSymbol = FALSE,
  CheckPH = TRUE,
  return_models = FALSE,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  Pthresh = 0.05,
  PVar = "PValue",
  Standardize = lifecycle::deprecated(),
  ReturnModels = lifecycle::deprecated(),
  method = c("cox", "kaplan_meier"),
  group_var = NULL,
  log_rank = FALSE
)
```

## Arguments

- data:

  Data frame containing the time, event, predictor, and covariate
  variables. When `design` is supplied, `data` provides the
  variable-label contract and the design variables provide the modeling
  data.

- time_var:

  Character scalar naming the follow-up-time variable.

- event_vars:

  Character vector naming event indicators.

- predictor_vars:

  Character vector naming predictors.

- covariates:

  Optional character vector naming adjustment variables.

- design:

  Optional `survey.design` whose variables contain all model variables.
  Models are fit with
  [`survey::svycoxph()`](https://rdrr.io/pkg/survey/man/svycoxph.html)
  when supplied.

- reference_levels:

  Optional named list or named character vector giving the reference
  level for categorical predictors. Unspecified predictors retain their
  first factor level.

- standardize:

  Logical. If `TRUE`, standardize numeric predictors and covariates
  within each model's complete-case analysis set.

- FDR:

  Logical. If `TRUE`, add `FDR`, adjusted across all returned rows using
  [`ApplyFDRCorrection()`](https://rdastgh1.github.io/SciDataReportR/reference/ApplyFDRCorrection.md).

- FDRAlpha:

  Legacy significance-threshold alias, retained in metadata. An
  explicitly supplied `Pthresh` takes precedence; `PVar` selects the
  p-value source.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- CheckPH:

  Logical. If `TRUE`, calculate the global
  [`survival::cox.zph()`](https://rdrr.io/pkg/survival/man/cox.zph.html)
  p-value for ordinary Cox models. Survey models return `NA`.

- return_models:

  Logical. If `TRUE`, retain fitted models in `ModelSummaries`.

- Relabel:

  Logical. If `TRUE`, use attached variable labels.

- TreatOrdinalAs:

  How ordered predictors and covariates are handled.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

- Standardize:

  Deprecated. Use `standardize`.

- ReturnModels:

  Deprecated. Use `return_models`.

- method:

  `"cox"` (default) or `"kaplan_meier"`.

- group_var:

  Optional categorical grouping variable for Kaplan-Meier. Supply one
  event and omit `predictor_vars` and `covariates` for this method.

- log_rank:

  Compare the groups with an unadjusted log-rank test. Requires at least
  two observed groups and events with overlapping follow-up.

## Value

For Kaplan-Meier, `Results` contains time, group, number at risk,
events, censored observations, survival estimates and 95% confidence
limits. `Summary` and `FormattedTable` report group sizes, events and
median survival time. `LogRank` contains the requested test or NULL.
`ModelSummaries` optionally retains the fitted curve. Both methods
include `Diagnostics` for coverage and `Metadata` for settings. Cox
regression returns the following components.

- `FormattedTable`: a report-facing `gt` table.

- `LargeTable`: a detailed `gt` table.

- `Results`: one row per predictor coefficient, with the tidy regression
  fields used by
  [`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)
  plus `Events`, `Concordance`, `PH_PValue`, and (when requested) `FDR`.

- `ModelSummaries`: fitted models when `return_models = TRUE`, otherwise
  `NULL`.

- `Metadata`: event coding, modeling engine, and analysis settings.

## Details

Supply one row per participant with follow-up to the event or last
contact. Kaplan-Meier uses
[`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)
and optionally
[`survival::survdiff()`](https://rdrr.io/pkg/survival/man/survdiff.html)
with rho = 0. Each group contributes a curve up to its last observation.
A missing median means the curve never reached 0.5. Use
[`Survival_Plot()`](https://rdastgh1.github.io/SciDataReportR/reference/Survival_Plot.md)
to display the curves or a forest plot of hazard ratios.

Each Cox model has the form
`Surv(time_var, event) ~ predictor + covariates`. Without `design`,
models are fit with
[`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html). When
`design` is a `survey.design`, the corresponding design variables are
used and models are fit with
[`survey::svycoxph()`](https://rdrr.io/pkg/survey/man/svycoxph.html).
`N` and `Events` are unweighted analytic row counts in both cases.
Survey intervals use the design-based covariance. A warning flags fewer
than 30 effective events per fitted coefficient using the Kish effective
sample size of the event weights. This heuristic does not assess
clustering or guarantee small-sample coverage.

Numeric events must be coded 0/1. Logical events use `TRUE` as the
event. For two-level factors, the second factor level is the event.
Character event variables are deliberately rejected so the event
ordering is never implicit.

## Statistical results and provenance

For Cox models see
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

Standard models use
[`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html).
Survey models use
[`survey::svycoxph()`](https://rdrr.io/pkg/survey/man/svycoxph.html).

Therneau T (2026). A Package for Survival Analysis in R. R package
version 3.8-6.
[doi:10.32614/CRAN.package.survival](https://doi.org/10.32614/CRAN.package.survival)

Lumley T (2026). survey: analysis of complex survey samples. R package
version 4.5.
[doi:10.32614/CRAN.package.survey](https://doi.org/10.32614/CRAN.package.survey)

## See also

[`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md),
[`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md),
[`ApplyFDRCorrection()`](https://rdastgh1.github.io/SciDataReportR/reference/ApplyFDRCorrection.md)

## Examples

``` r
df_Lung <- survival::lung
df_Lung$event <- df_Lung$status == 2
df_Lung$sex <- factor(df_Lung$sex, levels = 1:2, labels = c("Male", "Female"))
attr(df_Lung$time, "label") <- "Follow-up (days)"
attr(df_Lung$sex, "label") <- "Sex"
attr(df_Lung$event, "label") <- "Death"

# How long did it take for half of each group to experience the event?
km <- Survival_Analyze(df_Lung, "time", "event", method = "kaplan_meier",
  group_var = "sex", log_rank = TRUE)
km$FormattedTable


  


Sex
```
