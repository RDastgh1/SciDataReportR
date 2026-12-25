# Interpolate continuous longitudinal measurements relative to a referent

Estimate measurements at common target times independently for each
participant and variable. Time must already be numeric and aligned to a
referent of zero. No extrapolation or single-observation carrying is
performed.

## Usage

``` r
InterpolateLongitudinalData(
  data,
  id_var,
  time_var,
  variables,
  target_times = c(3, 6, 9),
  time_unit = "months",
  method = "monoH.FC",
  max_gap = NULL,
  max_distance = NULL,
  duplicate_times = "error",
  bounds = NULL,
  overshoot_action = "missing",
  plots = TRUE,
  plot_variables = NULL,
  plot_participants = NULL
)
```

## Arguments

- data:

  Longitudinal data frame, one row per participant/visit and one column
  per measurement. The input is not modified.

- id_var:

  Character scalar naming the participant ID column.

- time_var:

  Character scalar naming numeric time relative to zero.

- variables:

  Unique character vector of continuous numeric columns.

- target_times:

  Unique finite numeric target times. Default `c(3, 6, 9)`.

- time_unit:

  Character scalar describing the supplied time unit. Default
  `"months"`. No conversion is performed.

- method:

  One of `"monoH.FC"` (default), `"natural"`, `"fmm"`, or `"linear"`.

- max_gap:

  Optional positive finite maximum bracketing interval width.

- max_distance:

  Optional positive finite maximum distance from a target to each of its
  two supporting observations.

- duplicate_times:

  Duplicate participant/time policy: `"error"` (default), `"mean"`, or
  `"median"`. Aggregation uses nonmissing values per variable.

- bounds:

  Optional data frame with unique `Variable` entries and numeric `Lower`
  and `Upper` columns. Infinite limits are allowed, missing limits are
  not. Omitted variables are unrestricted.

- overshoot_action:

  One of `"missing"` (default), `"flag"`, or `"clamp"`. Applies to
  estimated values when the supporting cubic segment exceeds its
  endpoint range or the target estimate violates supplied bounds.
  Observed values are only flagged, never changed. Clamping uses the
  intersection of the local endpoint range and variable bounds; an empty
  intersection returns missing. Segment violations can be flagged even
  when the target is in range.

- plots:

  Logical; return built-in QC plots. No plots are saved.

- plot_variables:

  Optional unique subset of `variables` for trajectories.

- plot_participants:

  Optional unique participant IDs for trajectories. Both selectors must
  be supplied to generate trajectory pages.

## Value

A list containing:

- InterpolatedData:

  One row per participant/target, preserving participant
  first-appearance and target input order. Contains the original ID
  column, `TargetTime`, `ClosestVisitTime`, `VisitTimeDiff`, and
  measurement columns.

- Diagnostics:

  One row per participant/target/variable. `Value` is the returned
  estimate; `RawEstimate` precedes bounds handling; `Adjustment` is
  Value minus RawEstimate. Status is observed, interpolated, or missing.
  Includes reasons, actual method, usable observation count, closest
  usable observation, supporting times/values, distances, gap, segment
  extrema, `LocalBoundsViolation`, and `VariableBoundsViolation`.
  Missing reasons are no_observations, insufficient_observations,
  outside_range, max_gap, max_distance, numerical_failure,
  bounds_violation, or incompatible_bounds. Observed bound violations
  use reason observed_bounds_violation.

- VariableSummary:

  Counts and percentages by variable/target, explicit participant
  denominators, missing-reason counts, flags, and gap summaries.

- Metadata:

  Settings, labels, input dimensions, participant count, missing-time
  count, duplicate-key audit, and referent convention.

- Plots:

  EstimationStatus, VariableCoverage, GapDistribution, FlagSummary, and
  Trajectories (a named list of pages of six panels). Trajectory curves
  show only supported portions and are generated only for selected
  cases. Empty list when plots is FALSE.

## Details

Exact observations bypass gap restrictions. With exactly two usable
times, interpolation is linear and diagnostics record
`Method = "linear"`. Cubic segment extrema are checked analytically
using derivative roots, with a relative numerical tolerance of `1e-10`.
Duplicate aggregation precedes exact-observation detection. Missing
times are excluded but their participants remain in the output;
nonmissing infinite times or measurements are errors.

Visit proximity ignores measurement availability. Equally close visits
use the earlier time. Consult `Diagnostics` for variable-specific
support rather than treating `VisitTimeDiff` as measurement-specific
evidence.

Interpolating splines pass through observations, including measurement
noise; they do not supply uncertainty intervals. Targets on one
trajectory are not independent observations. All supplied usable visits
contribute to fitting, including visits after zero. No domains,
transformations, or covariate merges are calculated. Existing column
labels are used without requiring a codebook. R's `monoH.FC` preserves
monotonicity for monotone data, but can overshoot around turning points
in nonmonotone data. The independent segment audit detects these
excursions too; the default rejects affected segments.

## References

Interpolation uses
[`stats::approxfun()`](https://rdrr.io/r/stats/approxfun.html) or
[`stats::splinefun()`](https://rdrr.io/r/stats/splinefun.html).

R Core Team (2026). R: A Language and Environment for Statistical
Computing. R Foundation for Statistical Computing, Vienna, Austria.

## See also

[`FitLongitudinalMixedModels()`](https://rdastgh1.github.io/SciDataReportR/reference/FitLongitudinalMixedModels.md),
[`PlotFeatureTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureTrajectories.md),
[`PlotSamplingSchedule()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureTrajectories.md)

## Examples

``` r
df_Longitudinal <- data.frame(
  ID = rep(c("A", "B"), each = 4),
  Month = rep(c(0, 4, 8, 12), 2),
  Metabolite = c(10, 20, 12, 15, 6, 8, 7, 9)
)
vars_toInterpolate <- "Metabolite"
result <- InterpolateLongitudinalData(
  data = df_Longitudinal, id_var = "ID", time_var = "Month",
  variables = vars_toInterpolate, max_gap = 6,
  plot_variables = vars_toInterpolate, plot_participants = "A"
)
result$InterpolatedData
#> # A tibble: 6 × 5
#>   ID    TargetTime ClosestVisitTime VisitTimeDiff Metabolite
#>   <chr>      <dbl>            <dbl>         <dbl>      <dbl>
#> 1 A              3                4             1      18.8 
#> 2 A              6                4             2      NA   
#> 3 A              9                8             1      NA   
#> 4 B              3                4             1       7.71
#> 5 B              6                4             2      NA   
#> 6 B              9                8             1       7.29
result$Plots$EstimationStatus

result$Plots$Trajectories[[1]]
```
