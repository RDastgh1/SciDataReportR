# Export an anomaly review queue for collaborator decisions

Write Review, Evidence, Read me, Contributions and a hidden manifest.
The optional Contributions sheet has a separately validated explanation
fingerprint. Original values and evidence are read-only by convention
and verified on import; yellow review columns are editable. No source
data are changed.

## Usage

``` r
Anomaly_ExportReviewQueue(
  ReviewObj,
  file,
  overwrite = FALSE,
  layout = c("compact", "full")
)
```

## Arguments

- ReviewObj:

  An AnomalyReviewQueue from
  [`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md).

- file:

  Destination .xlsx path in an existing directory.

- overwrite:

  Allow replacement of an existing workbook? Default FALSE.

- layout:

  `"compact"` (the default) or `"full"`. Compact is built for scanning a
  queue: **one sheet and nothing else**, one line per finding, and only
  the columns a reviewer reads (order, record, measure, value, anomaly
  type, tier, codebook category, extreme value, why flagged) followed by
  the editable decision fields. A column empty for every finding is
  dropped, and the codebook category is dropped unless a codebook
  assigned a category to at least one screened column – supply
  `codebook` to
  [`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md)
  or
  [`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md)
  to sort and filter the sheet by category. The long explanations, the
  Evidence sheet and the snapshot manifest are **not written**, so a
  compact workbook cannot be read back by
  [`Anomaly_ImportReviewDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_ImportReviewDecisions.md)
  – it is a deliverable, not a round trip. Use `"full"` when decisions
  must be imported: every sheet, every column, cells wrapped over as
  many lines as their text needs.

## Value

The destination path, invisibly. Requires optional openxlsx and
jsonlite.

## Details

Reviewer fields are free text except dropdown status and priority. IDs,
observed values and proposed corrections are exported as text to
preserve leading zeros and prevent automatic date/number
reinterpretation. The workbook is not encrypted. Keep the R queue object
for importing decisions.

## See also

[`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md),
[`Anomaly_ImportReviewDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_ImportReviewDecisions.md)

## Examples

``` r
# \donttest{
df_Visits <- data.frame(Date = as.Date("2024-01-01") + 1:40)
df_Visits$Date[1] <- as.Date("2099-01-01")
fit <- Anomaly_Detect(df_Visits, "Date", methods = "dates")
queue <- Anomaly_CreateReviewQueue(fit)
fn_Review <- tempfile(fileext = ".xlsx")
Anomaly_ExportReviewQueue(queue, fn_Review, layout = "full")
# }
```
