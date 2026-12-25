# Summarize collaborator review decisions

Report what reviewers decided, after
[`Anomaly_ImportReviewDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_ImportReviewDecisions.md)
has copied a returned workbook into a queue. Read-only: source data is
never modified and no corrections are applied, so acting on the
decisions remains the analyst's judgement.

## Usage

``` r
Anomaly_SummarizeDecisions(
  ReviewObj,
  by = c("status", "variable", "analysis", "priority", "reviewer")
)
```

## Arguments

- ReviewObj:

  An `AnomalyReviewQueue`, normally one returned by
  [`Anomaly_ImportReviewDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_ImportReviewDecisions.md).

- by:

  Grouping for the counts: `status` (default), `variable`, `analysis`,
  `priority`, or `reviewer`.

## Value

A list with `Counts` (a tibble of issue counts by the requested grouping
and review status), `Corrections` (one row per issue with a proposed
correction, with its record, field, recorded value, proposed value,
reviewer and notes), and `Progress` (issues reviewed, outstanding and
the reviewed fraction). Unreviewed issues are counted, never dropped.

## See also

[`Anomaly_ImportReviewDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_ImportReviewDecisions.md),
[`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md)

Other data anomalies:
[`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md),
[`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md),
[`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md),
[`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md),
[`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md),
[`Anomaly_PlotTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_PlotTrajectories.md),
[`Anomaly_SaveExplorer()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SaveExplorer.md)

## Examples

``` r
set.seed(24)
df_Example <- data.frame(ID = 1:60, Visit = as.Date("2024-01-01") + c(0:58, 900))
result <- Anomaly_Detect(df_Example, "Visit", id_var = "ID", methods = "dates")
queue <- Anomaly_CreateReviewQueue(result)
Anomaly_SummarizeDecisions(queue)$Progress
#> # A tibble: 1 × 5
#>   Issues Reviewed Outstanding WithProposedCorrection ReviewedFraction
#>    <int>    <int>       <int>                  <int>            <dbl>
#> 1      1        0           1                      0                0
```
