# Detect unusual longitudinal changes and trajectories

Screen long-format repeated observations using empirical change rates,
leave-one-participant-out categorical transitions, or in-sample
mixed-model residuals. These diagnostics do not establish that either
endpoint is wrong.

## Usage

``` r
Anomaly_DetectLongitudinal(
  data,
  variables,
  id_var,
  time_var,
  stratify_by = NULL,
  methods = c("change", "transition"),
  covariates = NULL,
  thresholds = NULL,
  method_args = list(),
  Relabel = TRUE,
  seed = 23492L,
  codebook = NULL,
  flag_percentile = 0.99,
  TreatOrdinalAs = "Categorical"
)
```

## Arguments

- data:

  A data frame with uniquely named columns.

- variables:

  Unique character vector of model input columns. NULL (default) selects
  all supported columns except supplied ID and strata columns, reporting
  unsupported columns in Diagnostics. Names that `data` does not carry
  are skipped with a warning and recorded in an `absent_columns`
  diagnostic, so a stale entry in a long selection does not cost the
  run; `id_var`, `time_var` and `stratify_by` must exist, since a
  missing one would change what every finding means. RevalueData() is
  not required; absent codebook labels fall back to column names.
  Numeric codes remain numeric; explicitly recode categorical variables
  before detection.

- id_var:

  Required participant identifier column name.

- time_var:

  Required numeric, Date, or POSIXct time column. Dates and timestamps
  are converted to elapsed days; numeric times keep their units.

- stratify_by:

  Optional character vector defining independent fits and ranks.

- methods:

  Subset of `change`, `transition`, and `trajectory`.

- covariates:

  Optional character vector of fixed-effect covariates for trajectory
  models. Time is included automatically.

- thresholds:

  Optional named cutoffs for change, trajectory, or transition scores.
  Values at least the cutoff are flagged; otherwise flags are `NA`.

- method_args:

  Named lists keyed by method. Change and transition have no tunable
  settings. Trajectory accepts `control` for
  [`nlme::lmeControl()`](https://rdrr.io/pkg/nlme/man/lmeControl.html).

- Relabel:

  Use attached labels; record missing labels and fall back to names.

- seed:

  Non-negative integer seed; the caller's RNG state is restored.

- codebook:

  Optional labels/categories for presentation. Temporal modeling
  declarations apply to Anomaly_Detect(), not this longitudinal
  detector. Circular longitudinal outcomes and clock-only ordering are
  not supported.

- flag_percentile:

  Default cutoff for score-only methods, as in
  [`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md);
  default 0.99. NULL leaves change, trajectory and transition scores
  unflagged.

- TreatOrdinalAs:

  Keep ordered factors as categories or use `"Continuous"` to model
  their level ranks. ReviewData retains the original values.

## Value

A `DataAnomalyResult` with the same components as
[`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md).
`IntervalResults` links both original endpoint rows. `CellResults`
contains trajectory fitted values and residuals.

## Details

Change scores use median and MAD of change per elapsed time, requiring
ten intervals from five participants. Zero MAD leaves scores
unavailable. Transitions condition on the preceding category and exclude
all transitions from the scored participant, requiring ten reference
transitions from five other participants. Missing observations are
bridged to the next observed value; elapsed time is retained. Transition
probabilities are unsmoothed. Trajectories use linear elapsed time and a
random intercept, requiring three observed complete visits per eligible
participant and ten eligible participants. Scores are absolute in-sample
Pearson residuals, not calibrated prediction errors. Sparse histories
and failed fits remain unavailable. No score-based method flags
observations unless a threshold is supplied.

## References

[`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) fits the mixed
models.

Pinheiro J, Bates D, R Core Team (2026). nlme: Linear and Nonlinear
Mixed Effects Models. R package version 3.1-169.
[doi:10.32614/CRAN.package.nlme](https://doi.org/10.32614/CRAN.package.nlme)

## See also

[`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md),
[`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md),
[`Anomaly_PlotTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_PlotTrajectories.md)

Other data anomalies:
[`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md),
[`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md),
[`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md),
[`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md),
[`Anomaly_PlotTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_PlotTrajectories.md),
[`Anomaly_SaveExplorer()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SaveExplorer.md),
[`Anomaly_SummarizeDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SummarizeDecisions.md)

## Examples

``` r
df_Visits <- expand.grid(ID = seq_len(12), Time = 0:3)
df_Visits$Value <- sin(df_Visits$ID) + df_Visits$Time
result <- Anomaly_DetectLongitudinal(df_Visits, "Value", "ID", "Time",
  methods = "change")
result$IntervalResults
#> # A tibble: 36 × 15
#>    PreviousRow  .Row Method Stratum Variable Label PreviousValue        Observed
#>          <int> <int> <chr>    <int> <chr>    <chr> <chr>                <chr>   
#>  1           1    13 change       1 Value    Value 0.841470984807897    1.84147…
#>  2          13    25 change       1 Value    Value 1.8414709848079      2.84147…
#>  3          25    37 change       1 Value    Value 2.8414709848079      3.84147…
#>  4          10    22 change       1 Value    Value -0.54402111088937    0.45597…
#>  5          22    34 change       1 Value    Value 0.45597888911063     1.45597…
#>  6          34    46 change       1 Value    Value 1.45597888911063     2.45597…
#>  7          11    23 change       1 Value    Value -0.999990206550703   9.79344…
#>  8          23    35 change       1 Value    Value 9.79344929652459e-06 1.00000…
#>  9          35    47 change       1 Value    Value 1.0000097934493      2.00000…
#> 10          12    24 change       1 Value    Value -0.536572918000435   0.46342…
#> # ℹ 26 more rows
#> # ℹ 7 more variables: Elapsed <dbl>, Score <dbl>, Flag <lgl>,
#> #   Participant <chr>, Change <dbl>, Rate <dbl>, Status <chr>
```
