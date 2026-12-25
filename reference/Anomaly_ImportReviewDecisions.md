# Import collaborator decisions into an existing anomaly review snapshot

Validate a review workbook and copy only editable review fields into a
queue. Original source data and detection evidence are never changed.

## Usage

``` r
Anomaly_ImportReviewDecisions(ReviewObj, file)
```

## Arguments

- ReviewObj:

  An AnomalyReviewQueue from
  [`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md).

- file:

  Path to the review workbook exported with `layout = "full"`.

## Value

An updated AnomalyReviewQueue. The input object is unchanged. Omitted
issues and blank reviewer cells preserve existing decisions; an explicit
Unreviewed resets status. ReviewedOn must be a valid YYYY-MM-DD string.

## Details

Import requires the matching snapshot manifest, unique known issue IDs,
all original columns, and unchanged original findings and evidence.
Sorting rows is allowed. Review may contain a subset of issues; Evidence
must remain complete. Contributions, when present, must match their
separate explanation fingerprint and contents. Older four-sheet
workbooks remain supported. This checks accidental mismatches, not
malicious tampering.

## See also

[`Anomaly_ExportReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_ExportReviewQueue.md),
[`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md)

## Examples

``` r
# \donttest{
df_Visits <- data.frame(Date = as.Date("2024-01-01") + 1:40)
df_Visits$Date[1] <- as.Date("2099-01-01")
fit <- Anomaly_Detect(df_Visits, "Date", methods = "dates")
queue <- Anomaly_CreateReviewQueue(fit)
fn_Review <- tempfile(fileext = ".xlsx")
Anomaly_ExportReviewQueue(queue, fn_Review, layout = "full")
# After reviewing the workbook, import it into the same queue
reviewed <- Anomaly_ImportReviewDecisions(queue, fn_Review)
reviewed$Issues
#> # A tibble: 1 × 24
#>   IssueID  Analysis StudyID SourceRow ReviewCategory ReviewStatus Priority Label
#>   <chr>    <chr>    <chr>       <int> <chr>          <chr>        <chr>    <chr>
#> 1 6f3de85… Analysis NA              1 Implausible d… Unreviewed   Unassig… Date 
#> # ℹ 16 more variables: Observed <chr>, OtherLabel <chr>, OtherObserved <chr>,
#> #   Explanation <chr>, SuggestedCheck <chr>, ProposedCorrection <chr>,
#> #   SourceChecked <chr>, Reviewer <chr>, ReviewedOn <chr>, Notes <chr>,
#> #   OtherRow <int>, OtherStudyID <chr>, Context <chr>, Variable <chr>,
#> #   OtherVariable <chr>, EvidenceCount <int>
# }
```
