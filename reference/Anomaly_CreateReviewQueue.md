# Build a collaborator review queue from anomaly evidence

Convert flagged findings into specific, traceable issues without
changing source data. Study IDs are optional; source rows identify
records within a detection snapshot. Statistical rarity is kept separate
from reviewer-assigned priority.

## Usage

``` r
Anomaly_CreateReviewQueue(
  AnomalyObj,
  id_var = NULL,
  context_vars = NULL,
  include_ranked = TRUE,
  top_n = 10,
  codebook = NULL,
  variables = NULL
)
```

## Arguments

- AnomalyObj:

  A DataAnomalyResult or a uniquely named list of such results.
  Different analyses retain independent row namespaces.

- id_var:

  Optional retained ID column name. NULL uses each detector's ID
  metadata when available. An override can add retained IDs without
  refitting.

- context_vars:

  Optional character vector of additional retained columns to display.
  Recorded time and stratification columns are included automatically.

- include_ranked:

  Include high-scoring unflagged records in addition to native and
  cutoff-based flags? Default TRUE.

- top_n:

  Positive integer limit per method and stratum for unclassified ranked
  candidates, only when include_ranked is TRUE.

- codebook:

  Optional presentation codebook as in
  [`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md).
  Overrides matching saved labels/categories across analyses. Source
  detection objects, issue identities and evidence remain unchanged. The
  resolved catalog is retained in queue metadata for exploration and
  Excel.

- variables:

  Optional character vector of screened column names. NULL keeps every
  finding. Otherwise only findings attributed to a listed column are
  kept, together with whole-record findings, which are raised about no
  one field. Detection is unchanged: the models were fitted on the full
  selection, so a kept finding is still conditioned on every screened
  column, and coverage in Summary still describes the whole screen.

## Value

An AnomalyReviewQueue list with Issues, Evidence, Summary, Diagnostics,
Metadata, and Sources (unaltered original detection objects). Issues
contain editable ReviewStatus, Priority, ProposedCorrection,
SourceChecked, Reviewer, ReviewedOn and Notes. No corrections are
applied automatically.

## Details

Issue IDs are deterministic within a fingerprinted snapshot. Rows,
selected values or detection evidence changing create a different
snapshot; study IDs do not authorize transferring decisions between
snapshots. Related methods on the same field set and rows are
consolidated. Different date pairs stay separate. Method agreement is
not independent confirmation. For percentile-based longitudinal change
and transition screens, the queue links selected records to the
intervals attaining their maximum score. Tied intervals are retained.
Both endpoints of one interval can be flagged while the interval appears
only once. Ranked candidates remain separate from cutoff flags.
Previously saved queues retain their original evidence. The explorer and
Excel derive an unvalidated suggested review order from evidence tiers,
within-method/stratum midrank score percentiles, reference counts and
issue IDs. These presentation fields do not alter fingerprints, reviewer
priority or error probabilities. Existing queues retain membership.
Older conditional findings retain their original explanation; missing
structured group statistics remain unavailable.

## See also

[`Anomaly_ExportReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_ExportReviewQueue.md),
[`Anomaly_SummarizeDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SummarizeDecisions.md)

Other data anomalies:
[`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md),
[`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md),
[`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md),
[`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md),
[`Anomaly_PlotTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_PlotTrajectories.md),
[`Anomaly_SaveExplorer()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SaveExplorer.md),
[`Anomaly_SummarizeDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SummarizeDecisions.md)

## Examples

``` r
df_Example <- data.frame(Visit = as.Date("2020-01-01") + seq_len(40))
df_Example$Visit[1] <- as.Date("2099-01-01")
result <- Anomaly_Detect(df_Example, "Visit", methods = "dates")
queue <- Anomaly_CreateReviewQueue(result)
queue$Issues
#> # A tibble: 1 × 24
#>   IssueID  Analysis StudyID SourceRow ReviewCategory ReviewStatus Priority Label
#>   <chr>    <chr>    <chr>       <int> <chr>          <chr>        <chr>    <chr>
#> 1 43c152a… Analysis NA              1 Implausible d… Unreviewed   Unassig… Visit
#> # ℹ 16 more variables: Observed <chr>, OtherLabel <chr>, OtherObserved <chr>,
#> #   Explanation <chr>, SuggestedCheck <chr>, ProposedCorrection <chr>,
#> #   SourceChecked <chr>, Reviewer <chr>, ReviewedOn <chr>, Notes <chr>,
#> #   OtherRow <int>, OtherStudyID <chr>, Context <chr>, Variable <chr>,
#> #   OtherVariable <chr>, EvidenceCount <int>
```
