# Analyze a joint set of feature mediators

Fits an imputation-based natural effect model with
[`medflex::neImpute()`](https://rdrr.io/pkg/medflex/man/neImpute.html)
and
[`medflex::neModel()`](https://rdrr.io/pkg/medflex/man/neModel.html).
The indirect effect is the joint effect through the whole mediator set,
not separate feature effects. Causal interpretation requires temporal
ordering, adequate overlap, correct models, and absence of relevant
unmeasured exposure, mediator, and outcome confounding. The binary
outcome model reports effects on the log-odds scale. Joint proportions
mediated are not calculated.

## Usage

``` r
Mediation_AnalyzeJointFeatures(
  data,
  exposure_var,
  mediator_vars,
  outcome_var,
  outcome_type = c("continuous", "binary"),
  positive = NULL,
  covariates = NULL,
  n_boot = 1000L,
  seed = NULL,
  id_var = NULL
)
```

## Arguments

- data:

  Data frame with one row per participant. Ordered exposures, mediators
  and continuous outcomes use level ranks (1, 2, 3, ...).

- exposure_var, outcome_var:

  Exposure and outcome variable names.

- mediator_vars:

  Numeric feature mediator names.

- outcome_type:

  Continuous or binary outcome.

- positive:

  Positive level of a binary outcome.

- covariates:

  Baseline covariate variable names used in both models.

- n_boot:

  Number of bootstrap replicates.

- seed:

  Optional reproducible seed; the prior random state is restored.

- id_var:

  Optional participant ID column. When supplied, IDs must be complete
  and unique. These mediation models require one row per person.

## Value

`Model`, `Results`, `Effects`, `Audit`, and `Metadata`; model failures
are recorded in `Error`. All mediators share a complete-case sample.

## References

[`medflex::neImpute()`](https://rdrr.io/pkg/medflex/man/neImpute.html)
imputes the counterfactual outcomes used by
[`medflex::neModel()`](https://rdrr.io/pkg/medflex/man/neModel.html).

Steen J, Loeys T, Moerkerke B, Vansteelandt S (2017). medflex: An R
Package for Flexible Mediation Analysis using Natural Effect Models.
Journal of Statistical Software, 76(11), 1-46.
[doi:10.18637/jss.v076.i11](https://doi.org/10.18637/jss.v076.i11)

## See also

[`Mediation_AnalyzeFeatures()`](https://rdastgh1.github.io/SciDataReportR/reference/Mediation_AnalyzeFeatures.md),
[`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)

## Examples

``` r
# \donttest{
set.seed(1)
df_Study <- data.frame(Group = rep(0:1, 60))
df_Study$IL6 <- df_Study$Group + rnorm(120)
df_Study$CRP <- 0.5 * df_Study$Group + rnorm(120)
df_Study$Fatigue <- df_Study$IL6 + df_Study$CRP + rnorm(120)
fit <- Mediation_AnalyzeJointFeatures(df_Study, "Group", c("IL6", "CRP"),
  "Fatigue", seed = 12)
fit$Results
#>      Estimate Std. Error    z value     Pr(>|z|)        Term    ConfLow
#> 1  0.15248272  0.2157484  0.7067619 4.797145e-01 (Intercept) -0.2703763
#> 2 -0.02132542  0.1980405 -0.1076821 9.142479e-01   Exposure0 -0.4094777
#> 3  1.49332265  0.2683201  5.5654527 2.614727e-08   Exposure1  0.9674250
#>    ConfHigh
#> 1 0.5753417
#> 2 0.3668268
#> 3 2.0192203
# }
```
