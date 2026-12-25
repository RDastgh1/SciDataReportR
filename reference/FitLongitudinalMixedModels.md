# Fit longitudinal linear mixed-effects models

Fit one linear mixed-effects model per measurement using
[`lmerTest::lmer()`](https://rdrr.io/pkg/lmerTest/man/lmer.html). Each
participant has a random intercept. With a group variable, the
time-by-group interaction tests whether the average slopes differ by
group. Time is numeric. The model does not include random slopes. Wide
data use REML and coefficient t-tests by default. Long data use maximum
likelihood and Type III F-tests. P-values are adjusted across features
separately for each term.

## Usage

``` r
FitLongitudinalMixedModels(
  data,
  participant_id,
  draw_id,
  time_var,
  profile = c("wide", "long"),
  feature_vars = NULL,
  feature_var = NULL,
  value_var = NULL,
  group_var = NULL,
  covariates = NULL,
  assay_status = NULL,
  unassayed_status = "not_assayed",
  codebook = NULL,
  min_participants = 5,
  min_measurements = 8,
  adjust_method = "BH",
  reml = NULL,
  term_test = NULL
)
```

## Arguments

- data:

  Input data frame, either one row per draw (wide) or one row per draw
  and feature (long). Ordered measurements use level ranks (1, 2, 3,
  ...).

- participant_id, draw_id, time_var:

  Names of participant, draw, and time columns.

- profile:

  `"wide"` uses one row per participant and draw, with one column per
  feature. The defaults are REML and coefficient t-tests. `"long"` uses
  one row per participant, draw and feature. The defaults are maximum
  likelihood and Type III F-tests. Specify `reml` and `term_test`
  explicitly when comparing profiles.

- feature_vars:

  Numeric feature columns, required for `"wide"`.

- feature_var, value_var:

  Feature identifier and value columns, required for `"long"`.

- group_var:

  Optional categorical group variable for time-by-group interaction.

- covariates:

  Optional fixed-effect covariate column names.

- assay_status:

  Optional long-format assay-status column.

- unassayed_status:

  Status identifying unassayed measurements.

- codebook:

  Optional data frame with `Variable` and `Label` columns.

- min_participants, min_measurements:

  Minimum observed coverage.

- adjust_method:

  Method for AdjustedPValue within each term. FDR always uses BH.

- reml:

  Optional override for REML; `NULL` uses the profile default.

- term_test:

  Optional `"coefficient"` or `"type3"` override; `NULL` uses the
  profile default. Overrides may not reproduce the source package.

## Value

Review `$Coverage` for observed measurements, `$Results$N` for the
fitted sample size and `$Failures` for skipped features. `$Results`
includes model terms, test results and fit notes. BH adjustment is
separate for each term across features. `$Models`, `$ModelData` and
`$Metadata` retain the fits, long data and settings.

## Details

Each model requires at least two time points. Coverage counts include
only assayed, finite measurements with complete model variables.
`Observed` counts measurements before group and covariate exclusions.
Each participant and draw must have a single finite time. Numeric factor
labels in long data are read as values. Ordered measurements use their
level ranks.

`Results$Test` identifies the test for each row. Coefficient t-tests
give an estimate and standard error for each coefficient. A Type III
F-test tests a whole term and has no single coefficient estimate for
that row. Use `Diagnostics` for feature coverage and
`Diagnostics$Failures` for skipped fits.

## References

[`lmerTest::lmer()`](https://rdrr.io/pkg/lmerTest/man/lmer.html) fits
the mixed models using `lme4`.

Kuznetsova A, Brockhoff PB, Christensen RHB (2017). lmerTest Package:
Tests in Linear Mixed Effects Models. Journal of Statistical Software,
82(13), 1-26.
[doi:10.18637/jss.v082.i13](https://doi.org/10.18637/jss.v082.i13)

Bates D, Mächler M, Bolker B, Walker S (2015). Fitting Linear
Mixed-Effects Models Using lme4. Journal of Statistical Software, 67(1),
1-48. [doi:10.18637/jss.v067.i01](https://doi.org/10.18637/jss.v067.i01)

## See also

[`PlotFeatureTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureTrajectories.md),
[`InterpolateLongitudinalData()`](https://rdastgh1.github.io/SciDataReportR/reference/InterpolateLongitudinalData.md)

## Examples

``` r
library(dplyr)

set.seed(42)
df_Visits <- expand.grid(ID = 1:30, Month = c(0, 3, 6))
df_Visits$Draw <- seq_len(nrow(df_Visits))
df_Visits$Marker <- rnorm(30)[df_Visits$ID] +
  0.2 * df_Visits$Month + rnorm(nrow(df_Visits))
fit <- FitLongitudinalMixedModels(
  data = df_Visits, participant_id = "ID", draw_id = "Draw",
  time_var = "Month", profile = "wide", feature_vars = "Marker"
)
fit$Coverage
#>   Variable DisplayLabel Participants Measurements Observed ExcludedModelRows
#> 1   Marker       Marker           30           90       90                 0
#>   Timepoints Eligible NUnassayed NAssayedMissing
#> 1          3     TRUE          0               0
fit$Failures
#> # A tibble: 0 × 0
fit$Results %>% dplyr::select(Term, Estimate, PValue, FDR)
#>          Term   Estimate       PValue          FDR
#> 1 (Intercept) 0.03372612 8.970231e-01 8.970231e-01
#> 2       Month 0.21717813 4.369784e-06 4.369784e-06
```
