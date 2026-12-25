# Plot repeated feature measurements or a sampling schedule

Plot individual measurements over time. Use `PlotSamplingSchedule()` to
check when each participant contributed samples.

## Usage

``` r
PlotFeatureTrajectories(
  data,
  variables,
  id_var,
  time_var,
  group_var = NULL,
  codebook = NULL
)

PlotSamplingSchedule(data, id_var, time_var, group_var = NULL, codebook = NULL)
```

## Arguments

- data:

  One row per sample.

- variables:

  Numeric features to display in separate panels. Ordered factors
  selected here use level ranks (1, 2, 3, ...).

- id_var, time_var:

  Participant and time column names.

- group_var:

  Optional group column.

- codebook:

  Optional Variable and Label table.

## Value

A trajectory ggplot or a list of sampling and density plots.

## See also

[`FitLongitudinalMixedModels()`](https://rdastgh1.github.io/SciDataReportR/reference/FitLongitudinalMixedModels.md),
[`InterpolateLongitudinalData()`](https://rdastgh1.github.io/SciDataReportR/reference/InterpolateLongitudinalData.md)

## Examples

``` r
df_Visits <- expand.grid(ID = 1:12, Visit = 0:3)
# Simulate different starting values, trends and visit-to-visit variation.
baseline <- rnorm(12, 72, 6)
trend <- rnorm(12, 0, 2)
df_Visits$Pulse <- round(baseline[df_Visits$ID] +
  trend[df_Visits$ID] * df_Visits$Visit + rnorm(nrow(df_Visits), sd = 3))
PlotSamplingSchedule(df_Visits, "ID", "Visit")
#> $sampling

#> 
#> $density

#> 
PlotFeatureTrajectories(df_Visits, "Pulse", "ID", "Visit")
```
