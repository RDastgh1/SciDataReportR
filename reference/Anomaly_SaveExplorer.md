# Save an anomaly explorer as a standalone HTML file

Write the
[`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md)
dashboard to a single HTML file that a collaborator can open in any
browser without R, Quarto, or a network connection. Interactive
dependencies are inlined when pandoc is available.

## Usage

``` r
Anomaly_SaveExplorer(
  AnomalyObj,
  file,
  overwrite = FALSE,
  self_contained = TRUE,
  ...
)
```

## Arguments

- AnomalyObj:

  A detection result or an `AnomalyReviewQueue`, as in
  [`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md).

- file:

  Destination `.html` path in an existing directory.

- overwrite:

  Allow replacement of an existing file? Default FALSE.

- self_contained:

  Inline scripts, styles and data into one file using pandoc? Default
  TRUE. Without pandoc, a sidecar `_files` directory of dependencies is
  kept beside the HTML and a message says so; both must then be sent
  together.

- ...:

  Passed to
  [`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md),
  for example `title`, `IncludePlots`, `Detail` or `codebook`.

## Value

The destination path, invisibly. No input data is modified.

## See also

[`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md),
[`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md),
[`Anomaly_ExportReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_ExportReviewQueue.md)

Other data anomalies:
[`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md),
[`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md),
[`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md),
[`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md),
[`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md),
[`Anomaly_PlotTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_PlotTrajectories.md),
[`Anomaly_SummarizeDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SummarizeDecisions.md)

## Examples

``` r
set.seed(24)
df_Example <- data.frame(ID = 1:60, Visit = as.Date("2024-01-01") + c(0:58, 900))
result <- Anomaly_Detect(df_Example, "Visit", id_var = "ID", methods = "dates")
if (requireNamespace("DT", quietly = TRUE)) {
  Anomaly_SaveExplorer(result, file.path(tempdir(), "AnomalyExplorer.html"))
}
#> Wrote explorer: /tmp/Rtmpumk4Af/AnomalyExplorer.html
```
