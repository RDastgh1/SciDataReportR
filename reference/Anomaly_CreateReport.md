# Create a report of potential data errors

Identify unusual observations and potential data errors. Generate an
interactive HTML report and an Excel workbook for review. The original
dataset is unchanged.

## Usage

``` r
Anomaly_CreateReport(
  data,
  variables = NULL,
  id_var = NULL,
  stratify_by = NULL,
  file = NULL,
  output_dir = ".",
  longitudinal = NULL,
  title = "Data anomaly review",
  workbook = TRUE,
  explorer = TRUE,
  codebook = NULL,
  top_n = 10,
  overwrite = FALSE,
  review_variables = NULL,
  layout = c("compact", "full"),
  ...,
  Title = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame with uniquely named columns.

- variables:

  Model input columns, as in
  [`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md).
  NULL (default) selects all supported columns except ID and strata.

- id_var:

  Optional participant ID column name, retained for review.

- stratify_by:

  Optional character vector defining independent fits.

- file:

  Destination `.html` path for the explorer, in an existing directory.
  NULL (default) writes `DataAnomalyReview_<date>.html` into
  `output_dir`. The workbook replaces the extension with `.xlsx`.

- output_dir:

  Directory used when `file` is NULL. Default the working directory.

- longitudinal:

  NULL (default) for cross-sectional screening only, or a named list of
  [`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md)
  arguments, at least `time_var` and `variables`, run on the same `data`
  and added to the same queue as a second analysis.

- title:

  Dashboard title, also the report heading.

- workbook:

  Write the Excel review workbook? Default TRUE. Requires optional
  openxlsx and jsonlite.

- explorer:

  Write the standalone HTML explorer? Default TRUE. Requires optional DT
  and htmltools.

- codebook:

  Optional presentation codebook as in
  [`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md).

- top_n:

  Positive integer limit per method and stratum for unclassified
  score-only candidates added to the queue. Default 10.

- overwrite:

  Allow replacement of existing files? Default FALSE.

- review_variables:

  Optional character vector of screened column names limiting which
  findings the HTML explorer lists; whole-record findings are always
  listed. Detection and the Excel workbook are unaffected, so the
  workbook remains the complete record of findings.

- layout:

  Workbook layout. `"compact"` (the default) writes one visible sheet of
  one-line rows carrying the columns a reviewer scans and the editable
  decision fields; the supporting sheets and the remaining columns are
  hidden rather than dropped, so decisions still import. `"full"` shows
  every sheet and column with wrapped multi-line cells.

- ...:

  Passed to
  [`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md),
  for example `methods`, `thresholds`, `flag_percentile`, `method_args`,
  or the temporal arguments. The same `...` is not forwarded to the
  longitudinal detector; supply those settings inside `longitudinal`.

- Title:

  Deprecated. Use `title`.

## Value

Invisibly, a list with `Queue` (the `AnomalyReviewQueue`), `Results`
(named list of detection results) and `Files` (named character vector of
the paths written). Each written file is also reported with a message.

## Output files

Open the HTML report to explore flagged observations by participant. Use
the Excel workbook to record decisions and corrections. Review each flag
before changing the data.

To show only selected variables in the HTML report, use
`review_variables`. Whole-record findings are still shown. The workbook
includes all findings in the review queue. Check the identifiers in both
files before sharing.

## See also

[`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md),
[`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md),
[`Anomaly_SummarizeDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SummarizeDecisions.md)

Other data anomalies:
[`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md),
[`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md),
[`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md),
[`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md),
[`Anomaly_PlotTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_PlotTrajectories.md),
[`Anomaly_SaveExplorer()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SaveExplorer.md),
[`Anomaly_SummarizeDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SummarizeDecisions.md)

## Examples

``` r
# \donttest{
df_Visits <- data.frame(ID = 1:60, Visit = as.Date("2024-01-01") + c(0:58, 900))
if (all(vapply(c("DT", "htmltools", "openxlsx", "jsonlite"),
               requireNamespace, logical(1), quietly = TRUE))) {
  review <- Anomaly_CreateReport(df_Visits, "Visit", id_var = "ID",
    methods = "dates", file = tempfile(fileext = ".html"))
  review$Files
  head(review$Queue$Issues)
  names(review$Results)
}
#> Wrote explorer: /tmp/Rtmpumk4Af/file283a551e50eb.html
#> Wrote workbook: /tmp/Rtmpumk4Af/file283a551e50eb.xlsx
#> 1 issue(s) for review. Flags are review candidates, not confirmed errors.
#> [1] "Cross-sectional"
# }
```
