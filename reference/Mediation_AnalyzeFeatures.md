# Analyze individual feature mediators

Fits a linear mediator model and a continuous or binary outcome model
for each feature, using
[`mediation::mediate()`](https://rdrr.io/pkg/mediation/man/mediate.html)
for causal mediation estimates. These effects require appropriate
temporal ordering, consistency, overlap, correct models, and no relevant
unmeasured confounding, including confounding of the mediator-outcome
relation affected by exposure. Selection and testing in the same sample
are exploratory. For binary outcomes, effects are average probability
differences, not odds ratios.

## Usage

``` r
Mediation_AnalyzeFeatures(
  data,
  exposure_var,
  mediator_vars,
  outcome_var,
  outcome_type = c("continuous", "binary"),
  positive = NULL,
  control_value,
  treat_value,
  covariates = NULL,
  sims = 1000L,
  bootstrap = FALSE,
  adjust_method = "BH",
  family = c("requested", "valid"),
  include_proportion = FALSE,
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

- control_value, treat_value:

  Numeric exposure values for the contrast.

- covariates:

  Baseline covariate variable names used in both models.

- sims:

  Number of simulation draws or bootstrap replicates.

- bootstrap:

  Use bootstrap rather than quasi-Bayesian intervals.

- adjust_method:

  Method for adjustment of indirect-effect P-values.

- family:

  Adjust over requested mediators or valid tests.

- include_proportion:

  Include the engine's average proportion mediated. This is an average
  of treatment-specific indirect-to-total ratios; it may be unstable
  when total effects are near zero and may lie outside 0 to 1. It is not
  a fraction of an odds ratio for binary outcomes.

- seed:

  Optional reproducible seed; the prior random state is restored.

- id_var:

  Optional participant ID column. When supplied, IDs must be complete
  and unique. These mediation models require one row per person.

## Value

`Results`, per-feature `Fits` with included row indices, and `Metadata`.

## References

Mediation estimates come from
[`mediation::mediate()`](https://rdrr.io/pkg/mediation/man/mediate.html).

Tingley D, Yamamoto T, Hirose K, Keele L, Imai K (2014). mediation: R
Package for Causal Mediation Analysis. Journal of Statistical Software,
59(5), 1-38.
[doi:10.18637/jss.v059.i05](https://doi.org/10.18637/jss.v059.i05)

## See also

[`Mediation_AnalyzeJointFeatures()`](https://rdastgh1.github.io/SciDataReportR/reference/Mediation_AnalyzeJointFeatures.md),
[`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)

## Examples

``` r
# \donttest{
set.seed(1)
df_Study <- data.frame(Group = rep(0:1, 60))
df_Study$IL6 <- df_Study$Group + rnorm(120)
df_Study$CRP <- 0.5 * df_Study$Group + rnorm(120)
df_Study$Fatigue <- df_Study$IL6 + df_Study$CRP + rnorm(120)
fit <- Mediation_AnalyzeFeatures(df_Study, "Group", c("IL6", "CRP"), "Fatigue",
  control_value = 0, treat_value = 1, seed = 12)
fit$Results
#>   Mediator MediatorLabel   N IndirectEffect IndirectLow IndirectHigh PValue
#> 1      IL6           IL6 120      1.0534906   0.6328461    1.5139988  0.000
#> 2      CRP           CRP 120      0.4727573   0.1123851    0.8623958  0.012
#>   DirectEffect  DirectLow DirectHigh TotalEffect  TotalLow TotalHigh
#> 1    0.4239411 -0.0944550  0.9579514    1.477432 0.8616320  2.089755
#> 2    1.0045117  0.4871697  1.5400830    1.477269 0.8914716  2.071003
#>   ProportionMediated ProportionLow ProportionHigh Status Error PValueAdjusted
#> 1                 NA            NA             NA fitted  <NA>          0.000
#> 2                 NA            NA             NA fitted  <NA>          0.012
# }
```
