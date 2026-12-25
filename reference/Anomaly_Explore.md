# Explore data anomaly results interactively

Display coverage, scores, flags, explanations, and longitudinal
histories.

## Usage

``` r
Anomaly_Explore(
  AnomalyObj,
  title = "Data anomaly explorer",
  top_n = 10,
  TableHeight = 500,
  Detail = c("Compact", "Full"),
  IncludePlots = TRUE,
  codebook = NULL,
  variables = NULL,
  TopN = lifecycle::deprecated(),
  Title = lifecycle::deprecated()
)
```

## Arguments

- AnomalyObj:

  A result from
  [`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md)
  or
  [`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md),
  or an AnomalyReviewQueue from
  [`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md).
  Detection results are converted automatically; the issue worklist
  appears before the original technical views.

- title:

  Dashboard title.

- top_n:

  Positive integer retained for compatibility with earlier history
  previews. Interactive plots are selected individually; all rows are
  accessible.

- TableHeight:

  Positive scrolling table height in pixels, default 500. NULL also uses
  500 pixels for compatibility.

- Detail:

  `Compact` for collapsed detail sections, or `Full` to open them.

- IncludePlots:

  Logical; enable interactive distributions, date intervals and
  histories, drawn only when an issue is selected. Requires optional
  plotly; default TRUE selects and plots the first issue automatically
  when plotly is installed. Set FALSE for smaller HTML. Use
  [`Anomaly_PlotTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_PlotTrajectories.md)
  separately for selected histories.

- codebook:

  Optional presentation codebook as in
  [`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md).
  Overrides matching saved labels/categories for this view only,
  including older results. Does not refit models or change decisions and
  fingerprints.

- variables:

  Optional character vector of screened column names. NULL shows every
  finding. Otherwise the page lists only findings attributed to a listed
  column, together with whole-record findings, which are raised about no
  one field. This narrows the display only: detection is unchanged, the
  models were fitted on the full selection, so a shown finding is still
  conditioned on every screened column, and the coverage summary still
  describes the whole screen.

- TopN:

  Deprecated. Use `top_n`.

- Title:

  Deprecated. Use `title`.

## Value

An
[`htmltools::tagList()`](https://rstudio.github.io/htmltools/reference/tagList.html)
for Quarto, RStudio Viewer, or standalone HTML. No files are saved.
Requires DT and htmltools; interactive plots use the locally bundled
Plotly JavaScript, with no external services. Requires digest for queue
identity. Scores retain their native scales and are not error
probabilities.

## Details

Codebook category is distinct from issue type. Field findings retain
categories of affected variables; isolation records use the five largest
positive screening effects or saved SHAP contributions as suggested
inspection categories. Without positive explanations the category is
unspecified. Variable-level evidence supports findings and is not
independent confirmation.

The first review table groups findings by analysis, stratum, and
original variable. It orders variables by their strongest supported
evidence, then distinct affected-record count and variable name.
Selecting a variable filters the individual findings; Show all findings
resets that selection. Both tables carry a dropdown per categorical
column, covering extreme value, anomaly type, severity tier, codebook
category, method and analysis group; a column with fewer than two
distinct values is omitted. Whole-record combinations share the findings
table and do not count isolation screening leads as affected fields;
filter by anomaly type to list them on their own. Lightweight, lazily
rendered distribution previews highlight review values against retained
within-stratum data; conditional subgroup evidence remains in selected
details. Missingness uses observed/missing bars and clock times use
circular previews. Short reasons are shared with Excel; full
explanations remain in comparison details. Review decisions are shown in
selected details, not the main or printed queue.

Every finding carries one anomaly type from a fixed list, shown as a
sortable column on both tables with a matching filter, and one severity
tier: the rank of that kind of finding, also a sortable column, which
drives the suggested review order and is defined on the page. A value at
least ten times further from its column median than any other record is
marked as an extreme value and listed ahead of every tier. An anomaly
map above the tables draws one cell per modelled variable and record,
grey where nothing was reported and coloured by the kind of anomaly,
with the record, value and reason on hover. A cell takes its most
serious finding; findings with no attributed field, and fields outside
the modelled set, cannot be placed and are counted beneath it.
Developer-facing views are deliberately absent from the page: per-record
scores, per-cell evidence and screening diagnostics remain on the result
and queue objects and in the Excel workbook.

Row details are generated in the browser only when selected. The record
grid contains scores and context; retained source values are stored once
and looked up by original row key in a separate evidence panel. Grid
searches search grid columns, not source values inside unexpanded
details. Full opens section accordions but does not eagerly display
every record. Tables use deferred rendering and virtual scrolling; top_n
never limits table access.

## See also

[`Anomaly_SaveExplorer()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SaveExplorer.md),
[`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md)

Other data anomalies:
[`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md),
[`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md),
[`Anomaly_Detect()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Detect.md),
[`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md),
[`Anomaly_PlotTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_PlotTrajectories.md),
[`Anomaly_SaveExplorer()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SaveExplorer.md),
[`Anomaly_SummarizeDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SummarizeDecisions.md)

## Examples

``` r
if (interactive()) {
  df_Visits <- data.frame(Date = as.Date("2024-01-01") + 1:40)
  df_Visits$Date[1] <- as.Date("2099-01-01")
  fit <- Anomaly_Detect(df_Visits, "Date", methods = "dates")
  Anomaly_Explore(fit)
}
```
