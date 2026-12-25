# Plot retained histories for longitudinal anomaly review

Create ordinary ggplot objects without Plotly or a browser runtime.
Highlighted records are review candidates, not confirmed incorrect
values. Full retained histories are shown, with separate lines for
strata.

## Usage

``` r
Anomaly_PlotTrajectories(
  AnomalyObj,
  participants = NULL,
  variables = NULL,
  top_n = 10,
  TopN = lifecycle::deprecated()
)
```

## Arguments

- AnomalyObj:

  A result from
  [`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md).

- participants:

  Optional vector of participant IDs. NULL selects participants
  represented by the top-ranked evaluated records (native flags first).

- variables:

  Optional character vector of retained model variable names. NULL uses
  all model variables.

- top_n:

  Positive integer limiting automatic selection to the first top_n
  unique candidate records, not the number of visits in each plotted
  history.

- TopN:

  Deprecated. Use `top_n`.

## Value

A named list of ggplot objects, one per participant and variable. No
plots are saved. Names use participant IDs and codebook-derived labels.

## See also

[`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md)

Other data anomalies:
[`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md),
[`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md),
[`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md),
[`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md),
[`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md),
[`Anomaly_SaveExplorer()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SaveExplorer.md),
[`Anomaly_SummarizeDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SummarizeDecisions.md)

## Examples

``` r
# \donttest{
df_Visits <- expand.grid(ID = 1:12, Visit = 0:3)
df_Visits$Pulse <- rep(65:76, 4) + c(
  rep(0, 12),
   1, -3,  4, 0, 2, -2, 3, 2, -3, 1,  0, -1,
  -1,  0,  3, 1, 0, -1, 4, 1,  0, 2, -2, -1,
   2,  0, -1, 3, 1,  2, 1, 3, -4, 2,  3,  2
)
df_Visits$Pulse[df_Visits$ID == 2 & df_Visits$Visit == 2] <- 150
fit <- Anomaly_DetectLongitudinal(df_Visits, "Pulse", "ID", "Visit",
  methods = "change")
subset(fit$Results, Flag)
#> # A tibble: 2 × 11
#>    .Row Method Stratum Status    Score Flag  Threshold Explanation    Rank    ID
#>   <int> <chr>    <int> <chr>     <dbl> <lgl>     <dbl> <chr>         <int> <int>
#> 1    14 change       1 evaluated  29.0 TRUE       29.0 Maximum scor…     1     2
#> 2    26 change       1 evaluated  29.0 TRUE       29.0 Maximum scor…     1     2
#> # ℹ 1 more variable: Visit <int>
Anomaly_PlotTrajectories(fit, participants = 2, top_n = sum(fit$Results$Flag))[[1]]

# }
```
