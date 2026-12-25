# Comparing and Merging Datasets

## What does one row represent?

A participant can have one baseline record and several laboratory
visits. If the analysis uses one row per visit, the participant ID will
repeat after the join. If the analysis uses one row per participant,
first decide which visit to keep.

Use
[`Merge_SafeMerge()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_SafeMerge.md)
to join the data and check the result. Set `expected_relationship`
before merging. For example, `"one-to-many"` allows several laboratory
records for each baseline ID.

| Question | Function |
|:---|:---|
| Did anything change in the new export? | [`Dataset_Compare()`](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_Compare.md) and `comparison$Plots` |
| Are parts of the same form on separate rows? | [`Merge_FragmentedRecords()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_FragmentedRecords.md) |
| What happens to the number of participants and visits after the join? | [`Merge_SafeMerge()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_SafeMerge.md) |
| Which draw was closest to the visit and within the allowed window? | [`Merge_ByClosestTime()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_ByClosestTime.md) |
| Someone already merged the files. Does the result agree with the source files? | [`Merge_Validate()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md) |
| Which records need review? | [`Merge_Detail()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Detail.md), [`Merge_PlotValidation()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_PlotValidation.md) and [`Merge_ExploreValidation()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_ExploreValidation.md) |
| Which joins in the report need follow-up? | [`Merge_SummaryTable()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_SummaryTable.md) |

``` r

library(SciDataReportR)
library(survival)
```

## Comparing two exports

Check what changed between two exports before replacing the old file.
Here each row is one participant. Both exports have five rows, but one
participant left the dataset and another was added.

``` r

df_Old <- data.frame(
  ParticipantID = 1:5, Ab_42 = c(30, 42, 37, 49, 51),
  Visit = rep("Baseline", 5)
)
df_New <- data.frame(
  ParticipantID = 2:6, Ab_42 = c(42, 39, 49, 51, 55),
  CollectionYear = rep(2025, 5)
)
comparison <- Dataset_Compare(df_Old, df_New, keys = "ParticipantID")
comparison$Summary
#> # A tibble: 1 × 31
#>   OldRows NewRows RowDifference OldColumns NewColumns ColumnDifference
#>     <int>   <int>         <int>      <int>      <int>            <int>
#> 1       5       5             0          3          3                0
#> # ℹ 25 more variables: OldUniqueKeys <int>, NewUniqueKeys <int>,
#> #   MatchingKeys <int>, OldMatchRate <dbl>, NewMatchRate <dbl>,
#> #   AddedRecords <int>, RemovedRecords <int>, AddedVariables <int>,
#> #   RemovedVariables <int>, SchemaChangeCount <int>,
#> #   NameRepairDifferences <int>, VariablesSkippedFromCellComparison <int>,
#> #   CommonVariablesMapped <int>, CommonVariablesCompared <int>,
#> #   ComparedKeys <int>, ComparedCells <int>, DuplicateKeyGroups_Old <int>, …
comparison$ModifiedValues
#> # A tibble: 1 × 9
#>   ParticipantID Variable OldVariable NewVariable OldValue NewValue OldClass
#>   <chr>         <chr>    <chr>       <chr>       <chr>    <chr>    <chr>   
#> 1 3             Ab_42    Ab_42       Ab_42       37       39       numeric 
#> # ℹ 2 more variables: NewClass <chr>, ChangeType <chr>
```

Both files have unique IDs and no missing IDs. Participant 1 is missing
from the new export and participant 6 is new. Amyloid beta 42 (`Ab_42`)
changed from 37 to 39 for participant 3. The new export dropped Visit
and added CollectionYear.

``` r

comparison$Plots$StructureChanges
```

![](merge-qc-workflow_files/figure-html/PlotExportChanges-1.png)

The figure shows one addition and one removal. Use
`comparison$Plots$TopChangedVariables` to see which measurements changed
most. For hover details, set `interactive = TRUE` in
[`Dataset_Compare()`](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_Compare.md).
Check the IDs and example values in the hover text before sharing the
report. Set `return_plots = FALSE` to skip the figures.

For a larger file, use `Dataset_ExploreComparison(comparison)` to review
individual changes.

## Are these two visits or one incomplete form?

Participant 1 has a pulse recorded on one row and a fatigue score on
another. Both entries came from the same visit. Keeping the first row
would drop the fatigue score.

``` r

df_Parts <- data.frame(
  id = c(1L, 1L, 2L), day = c(0L, 0L, 0L), part = c(1L, 2L, 1L),
  Pulse = c(76, NA, 74), Fatigue = c(NA, 4, 5)
)
stopifnot(!anyNA(df_Parts[c("id", "day", "part")]),
          !anyDuplicated(df_Parts[c("id", "day", "part")]))
df_Visits <- Merge_FragmentedRecords(
  df_Parts, id_var = "id", date_var = "day", session_var = "part",
  conflicts = "error"
)
stopifnot(setequal(df_Visits$id, df_Parts$id),
          !anyDuplicated(df_Visits[c("id", "day")]),
          sum(df_Visits$n_rows_collapsed) == nrow(df_Parts))
df_Visits
#> # A tibble: 2 × 6
#>      id   day first_session n_rows_collapsed Pulse Fatigue
#>   <int> <int>         <int>            <int> <dbl>   <dbl>
#> 1     1     0             1                2    76       4
#> 2     2     0             1                1    74       5
```

Three rows become two visits. Both participants are accounted for.
`first_session` identifies the first part and `n_rows_collapsed` gives
the number of source records. If both rows have a pulse and the values
differ, `conflicts = "error"` stops the analysis. Check the collection
times. Two separate measurements on the same day may both be valid.

## Match baseline records to all visits

The `survival` package ships two related datasets from the Mayo Clinic
primary biliary cholangitis trial:

- `pbc`: baseline data, one row per patient (418 patients, including 106
  who did not participate in the randomized trial),
- `pbcseq`: longitudinal follow-up labs, multiple rows per patient (only
  the 312 trial participants).

Use `id` to match participants across the two datasets.

``` r

df_Baseline <- pbc[, c("id", "age", "sex", "trt", "stage")]
df_Labs <- pbcseq[, c("id", "day", "bili", "albumin", "platelet")]

m_pbc <- Merge_SafeMerge(
  df_Baseline,
  df_Labs,
  by = "id",
  name = "pbc baseline + follow-up labs",
  expected_relationship = "one-to-many"
)
```

The merged data are in `m_pbc$data`. Review the number of matched IDs,
rows and columns in `m_pbc$log`.

``` r

m_pbc$log
#> # A tibble: 1 × 27
#>   Merge        Status ReadyForAnalysis RowsBefore RowsAfter ColsBefore ColsAfter
#>   <chr>        <chr>  <lgl>                 <int>     <int>      <int>     <int>
#> 1 pbc baselin… WARNI… TRUE                    418      2051          5         9
#> # ℹ 20 more variables: ExpectedColsAdded <int>, ActualColsAdded <int>,
#> #   ExpectedRelationship <chr>, DetectedRelationship <chr>,
#> #   RelationshipMatchesExpected <lgl>, MatchedKeys <int>, LeftUniqueKeys <int>,
#> #   MatchRate <dbl>, DuplicateKeyBlockers <int>, DuplicateKeyGroups_Left <int>,
#> #   DuplicateKeyGroups_Right <int>, DuplicateKeyGroups_Merged <int>,
#> #   DuplicateKeyGroups <int>, UnresolvedDupVars <int>,
#> #   NewUnresolvedDupVars <int>, InheritedUnresolvedDupVars <int>, …
```

Use `m_pbc$summary` to display the checks in a report.

``` r

m_pbc$summary
```

| Metric | Value |
|:---|:---|
| Status | WARNING |
| Rows (before -\> after) | 418 -\> 2051 |
| Columns (before -\> after) | 5 -\> 9 |
| Columns added (expected vs actual) | expected +4; actual +4 |
| Expected relationship | one-to-many |
| Detected relationship | one-to-many |
| Relationship matches expected | TRUE |
| Keys matched | 312 / 418 |
| Match rate | 74.6% |
| Duplicate key blockers | 0 |
| Duplicate key groups left/right/merged | 0 / 285 / 285 |
| Unresolved duplicate variables before merge | 0 |
| Unresolved duplicate variables after merge | 0 |
| New unresolved duplicate variables | 0 |
| Inherited unresolved duplicate variables | 0 |
| Overlapping variables before merge | 0 |
| Key harmonization | Key types already compatible. |
| Duplicate variable note | No unresolved duplicate variable pairs detected. |
| Note | Match rate below threshold: 74.6% matched; threshold is 95%. |

pbc baseline + follow-up labs {.table .table
style="width: auto !important; margin-left: auto; margin-right: auto;"}

Of 418 baseline participants, 312 have a record in `pbcseq`. The 106
unmatched participants were outside the randomized trial. The match rate
of 74.6% is below the default 95% threshold, so the log reports a
warning.

Neither file has missing IDs. All baseline IDs are unique and 285 IDs
have multiple visits. The join adds 1,633 rows and four columns. The
2,051 rows in the result include the 106 participants without follow-up
measurements.

``` r

sum(is.na(df_Baseline$id))
#> [1] 0
sum(is.na(df_Labs$id))
#> [1] 0
sum(duplicated(df_Baseline$id))
#> [1] 0
sum(table(df_Labs$id) > 1)
#> [1] 285
length(setdiff(df_Labs$id, df_Baseline$id))
#> [1] 0
dim(m_pbc$data)
#> [1] 2051    9
```

Use
[`Merge_Detail()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Detail.md)
to see the first five unmatched IDs.

``` r

Merge_Detail(m_pbc, top_n = 5)
```

| Check | Count | Status | Details |
|:---|---:|:---|:---|
| Key Types | 0.000 | PASS | Key storage classes match across datasets. |
| Missing Keys | 0.000 | PASS | No missing key rows detected. |
| Expected Relationship | 0.000 | PASS | Detected relationship matches expected_relationship = ‘one-to-many’. |
| Duplicate Keys | 0.000 | PASS | No duplicate key blockers detected for the expected relationship. |
| Coverage | 106.000 | WARNING | Some complete key combinations appear only in one source dataset. |
| Row Count | 1.000 | WARNING | MergedData row count changed. This may be expected for one-to-many, many-to-many, or auto relationship checks. |
| Row Inflation | 1.054 | WARNING | MergedData has more rows than expected. Review whether row multiplication was intentional. |
| Overlapping Variables | 0.000 | PASS | No non-key variables overlap across source datasets. |
| Unresolved Duplicate Variables | 0.000 | PASS | No unresolved duplicate variable pairs detected. |
| Variable Conflicts | 0.000 | PASS | No duplicated-variable value conflicts detected. |
| Suspicious Conflicts | 0.000 | PASS | No low-agreement or class-mismatched duplicated variables detected. |
| Merge Readiness | 0.000 | PASS | No major merge-integrity blockers detected. |

pbc baseline + follow-up labs: validation checks {.table}

| id  |
|:----|
| 313 |
| 314 |
| 315 |
| 316 |
| 317 |

pbc baseline + follow-up labs: keys only in left data (showing up to 5
of 106) {.table}

## Keep the visit closest to enrollment

Suppose instead you want a one-row-per-patient dataset containing the
lab draw closest to enrollment.
`Merge_SafeMerge(method = "closest_time")` calls
[`Merge_ByClosestTime()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_ByClosestTime.md),
matching on `id` exactly and picking the `df_Labs` row whose `day` is
nearest to each baseline row’s time (enrollment is day 0 here).

``` r

df_Enrollment <- df_Baseline
df_Enrollment$enroll_day <- 0

m_closest <- Merge_SafeMerge(
  df_Enrollment,
  df_Labs,
  by = "id",
  name = "closest lab to enrollment",
  method = "closest_time",
  time_var_before = "enroll_day",
  time_var_add = "day"
)

m_closest$log
#> # A tibble: 1 × 27
#>   Merge        Status ReadyForAnalysis RowsBefore RowsAfter ColsBefore ColsAfter
#>   <chr>        <chr>  <lgl>                 <int>     <int>      <int>     <int>
#> 1 closest lab… FAIL   FALSE                   418       418          6        10
#> # ℹ 20 more variables: ExpectedColsAdded <int>, ActualColsAdded <int>,
#> #   ExpectedRelationship <chr>, DetectedRelationship <chr>,
#> #   RelationshipMatchesExpected <lgl>, MatchedKeys <int>, LeftUniqueKeys <int>,
#> #   MatchRate <dbl>, DuplicateKeyBlockers <int>, DuplicateKeyGroups_Left <int>,
#> #   DuplicateKeyGroups_Right <int>, DuplicateKeyGroups_Merged <int>,
#> #   DuplicateKeyGroups <int>, UnresolvedDupVars <int>,
#> #   NewUnresolvedDupVars <int>, InheritedUnresolvedDupVars <int>, …
```

Check the number of rows and the number of distinct IDs. Both should be
418. The source laboratory file still contains repeated IDs because
there are multiple visits.

``` r

nrow(m_closest$data)
#> [1] 418
length(unique(m_closest$data$id))
#> [1] 418
```

Before comparing baseline with follow-up, check whether the selected
record is the enrollment draw. A participant can have only one match and
still have the wrong visit.

### How close is close enough?

If the protocol allows a draw within 30 days of enrollment, a draw six
months later is ineligible even if it is the only one available. Both
time variables are in days. Set `ties = "error"` so equally close draws
are flagged for review.

``` r

matched <- Merge_ByClosestTime(
  df_Enrollment, df_Labs, TimeVar1 = "enroll_day", TimeVar2 = "day",
  keys = "id", max_time_difference = 30, ties = "error"
)
df_Window <- matched$merged_dataframe
stopifnot(!anyNA(df_Window$id), !anyDuplicated(df_Window$id),
          setequal(df_Window$id, df_Enrollment$id),
          all(abs(df_Window$day - df_Window$enroll_day) <= 30, na.rm = TRUE))
table(df_Window$day - df_Window$enroll_day, useNA = "always")
#> 
#>    0 <NA> 
#>  312  106
dim(df_Window) - dim(df_Enrollment)
#> [1] 0 4
```

All 312 matched participants have a draw on day 0. The other 106 have no
lab record. The join adds four columns and no rows. For a follow-up
analysis, those 312 draws would still be baseline measurements.

## Check duplicate IDs and conflicting values

In this example, ID 2 has two device records. Both datasets contain
`sex`. Check whether the two entries for ID 2 agree with the
demographics file.

``` r

df_Demographics <- data.frame(
  id = 1:6, # integer
  sex = c("F", "M", "F", "F", "M", "F"),
  age = c(54, 61, 47, 66, 58, 50)
)

df_DeviceData <- data.frame(
  id = c(1, 2, 2, 5, 7), # double, with id 2 duplicated
  sex = c("F", "F", "M", "M", "F"), # the first entry for ID 2 differs from demographics
  score = c(0.82, 0.75, 0.71, 0.64, 0.90)
)

m_synth <- Merge_SafeMerge(
  df_Demographics,
  df_DeviceData,
  by = "id",
  name = "demographics + device data"
)

m_synth$log
#> # A tibble: 1 × 27
#>   Merge        Status ReadyForAnalysis RowsBefore RowsAfter ColsBefore ColsAfter
#>   <chr>        <chr>  <lgl>                 <int>     <int>      <int>     <int>
#> 1 demographic… FAIL   FALSE                     6         7          3         5
#> # ℹ 20 more variables: ExpectedColsAdded <int>, ActualColsAdded <int>,
#> #   ExpectedRelationship <chr>, DetectedRelationship <chr>,
#> #   RelationshipMatchesExpected <lgl>, MatchedKeys <int>, LeftUniqueKeys <int>,
#> #   MatchRate <dbl>, DuplicateKeyBlockers <int>, DuplicateKeyGroups_Left <int>,
#> #   DuplicateKeyGroups_Right <int>, DuplicateKeyGroups_Merged <int>,
#> #   DuplicateKeyGroups <int>, UnresolvedDupVars <int>,
#> #   NewUnresolvedDupVars <int>, InheritedUnresolvedDupVars <int>, …
```

``` r

m_synth$summary
```

| Metric | Value |
|:---|:---|
| Status | FAIL |
| Rows (before -\> after) | 6 -\> 7 |
| Columns (before -\> after) | 3 -\> 5 |
| Columns added (expected vs actual) | expected +2; actual +2 |
| Expected relationship | one-to-one |
| Detected relationship | one-to-many |
| Relationship matches expected | FALSE |
| Keys matched | 3 / 6 |
| Match rate | 50% |
| Duplicate key blockers | 2 |
| Duplicate key groups left/right/merged | 0 / 1 / 1 |
| Unresolved duplicate variables before merge | 0 |
| Unresolved duplicate variables after merge | 1 |
| New unresolved duplicate variables | 1 |
| Inherited unresolved duplicate variables | 0 |
| Overlapping variables before merge | 1 |
| Key harmonization | id: integer / numeric -\> numeric |
| Duplicate variable note | Merged data contains 1 new unresolved duplicate variable pair(s) introduced by this merge. |
| Note | Rows changed after merge, but expected_relationship should preserve left-side row count. |

demographics + device data {.table .table
style="width: auto !important; margin-left: auto; margin-right: auto;"}

IDs 3, 4 and 6 have no device record. ID 7 has no demographics record.
There are no missing IDs. The duplicate for ID 2 increases the row count
from six to seven. The join adds two columns, `sex.y` and `score`, and
renames the original `sex` column to `sex.x`. Check the source records
before choosing a value for ID 2.

``` r

Merge_Detail(m_synth)
```

| Check | Count | Status | Details |
|:---|---:|:---|:---|
| Key Types | 1.000 | WARNING | At least one key has different storage classes across datasets. Keys were coerced to character for auditing. |
| Missing Keys | 0.000 | PASS | No missing key rows detected. |
| Expected Relationship | 2.000 | FAIL | Detected relationship is one-to-many, but expected_relationship = ‘one-to-one’. Duplicate key blockers: 2. |
| Duplicate Keys | 2.000 | FAIL | Duplicate complete key combinations violate the expected relationship. |
| Coverage | 4.000 | WARNING | Some complete key combinations appear only in one source dataset. |
| Row Count | 1.000 | FAIL | MergedData row count changed even though the expected relationship should preserve left-side row count. |
| Row Inflation | 1.167 | WARNING | MergedData has more rows than expected. Review whether row multiplication was intentional. |
| Overlapping Variables | 1.000 | WARNING | Variables appear in both source datasets but were not specified as keys. |
| Unresolved Duplicate Variables | 1.000 | FAIL | MergedData still contains unresolved .x/.y or \_x/\_y variable pairs. |
| Variable Conflicts | 4.000 | WARNING | At least one duplicated variable pair contains conflicting values. |
| Suspicious Conflicts | 1.000 | WARNING | At least one duplicated variable has low agreement or mismatched classes. |
| Merge Readiness | 1.000 | FAIL | Major merge-integrity blockers detected. Review failed checks. |

demographics + device data: validation checks {.table}

| id  |
|:----|
| 3   |
| 4   |
| 6   |

demographics + device data: keys only in left data (showing up to 10 of
3) {.table}

| id  |
|:----|
| 7   |

demographics + device data: keys only in right data (showing up to 10 of
1) {.table}

| Variable |
|:---------|
| sex      |

demographics + device data: overlapping non-key variables {.table}

| Variable | XVariable | YVariable | LeftClass | RightClass | Agreement | Conflicts | MissingnessConflicts | BothMissing | TotalRows |
|:---|:---|:---|:---|:---|---:|---:|---:|---:|---:|
| sex | sex.x | sex.y | character | character | 42.86 | 4 | 3 | 0 | 7 |

demographics + device data: suspicious duplicate-variable conflicts
{.table style="width:100%;"}

### What if the files have already been merged?

Use
[`Merge_Validate()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md)
with the two source files and the merged data. Here the device file is
supposed to contain one record per participant. Specify that requirement
even though the duplicate is already apparent.

``` r

audit <- Merge_Validate(
  LeftData = df_Demographics, RightData = df_DeviceData,
  MergedData = m_synth$data, keys = "id",
  expected_relationship = "one-to-one"
)
audit$ReadyForAnalysis
#> [1] FALSE
audit$VariableConflicts
#> # A tibble: 4 × 5
#>   id    Variable LeftValue RightValue ConflictType                
#>   <chr> <chr>    <chr>     <chr>      <chr>                       
#> 1 2     sex      M         F          Different non-missing values
#> 2 3     sex      F         <NA>       Left present, Right missing 
#> 3 4     sex      F         <NA>       Left present, Right missing 
#> 4 6     sex      F         <NA>       Left present, Right missing
audit$SuggestedActions
#> # A tibble: 10 × 2
#>    Priority Action                                                              
#>    <chr>    <chr>                                                               
#>  1 Medium   Review key type mismatch for id (Left: integer; Right: numeric; Mer…
#>  2 High     Review expected relationship. Expected one-to-one but detected one-…
#>  3 High     Investigate duplicate key blockers for expected relationship: 2 dup…
#>  4 High     Review row count change. This expected relationship should preserve…
#>  5 Medium   Review overlapping non-key variable: sex. If dplyr join was run wit…
#>  6 High     Resolve duplicated variable pair: sex.                              
#>  7 Medium   Review 3 complete key combination(s) present only in LeftData.      
#>  8 Medium   Review 1 complete key combination(s) present only in RightData.     
#>  9 Medium   Review 4 conflict(s) for duplicated variable sex.                   
#> 10 Medium   Inspect suspicious duplicated variable sex (Agreement: 42.86%; Left…
```

One device record for ID 2 agrees with the demographics file and one
doesn’t. Keeping the row that agrees could attach the wrong device score
to the participant. Check the device assignment and collection date
first. For a join made with
[`Merge_SafeMerge()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_SafeMerge.md),
the original checks are also available in `m_synth$validation`.

### The same merge as figures

[`Merge_PlotValidation()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_PlotValidation.md)
renders the identical diagnostics as ggplot figures. `Plot = "All"`
returns them as a named list, so a report can include only the ones that
matter for the merge at hand.

``` r

plots_synth <- Merge_PlotValidation(
  m_synth$validation,
  Plot = "All",
  interactive = FALSE
)
names(plots_synth)
#> [1] "Checks"    "Coverage"  "JoinAudit" "Agreement" "Conflicts"
```

The first plot summarizes the individual checks.

``` r

plots_synth$Checks
```

![](merge-qc-workflow_files/figure-html/ReviewChecks-1.png)

The coverage plot separates matched IDs from those found in only one
file.

``` r

plots_synth$Coverage
```

![](merge-qc-workflow_files/figure-html/ReviewCoverage-1.png)

### Interactive review with Merge_ExploreValidation()

Use
[`Merge_ExploreValidation()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_ExploreValidation.md)
to search the unmatched IDs and inspect conflicts. Set `Detail = "Full"`
to open the detail sections by default. Use
[`Merge_Detail()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Detail.md)
to include the findings in a report.

``` r

Merge_ExploreValidation(
  m_synth$validation,
  title = "Demographics + device data",
  Detail = "Compact"
)
```

Demographics + device data

Interactive review of merge integrity from Merge_Validate().

Validation checks

Search, filter, sort, and expand rows to inspect merge-integrity
examples. INFO rows summarize rows, columns, and unique keys across the
source and merged datasets.

Coverage explorer (4 unmatched)

Review matching, left-only, and right-only key combinations.

Duplicate-variable conflicts (1 variable)

Expand a variable to review conflicting .x and .y values side by side.

Suggested actions

Recommended next steps generated from the merge audit.

## Review all merges

Set `flagged_only = TRUE` to see merges with warnings or failures.

``` r

Merge_SummaryTable(
  list(m_pbc$log, m_closest$log, m_synth$log),
  flagged_only = TRUE
)
#> # A tibble: 3 × 27
#>   Merge        Status ReadyForAnalysis RowsBefore RowsAfter ColsBefore ColsAfter
#>   <chr>        <chr>  <lgl>                 <int>     <int>      <int>     <int>
#> 1 pbc baselin… WARNI… TRUE                    418      2051          5         9
#> 2 closest lab… FAIL   FALSE                   418       418          6        10
#> 3 demographic… FAIL   FALSE                     6         7          3         5
#> # ℹ 20 more variables: ExpectedColsAdded <int>, ActualColsAdded <int>,
#> #   ExpectedRelationship <chr>, DetectedRelationship <chr>,
#> #   RelationshipMatchesExpected <lgl>, MatchedKeys <int>, LeftUniqueKeys <int>,
#> #   MatchRate <dbl>, DuplicateKeyBlockers <int>, DuplicateKeyGroups_Left <int>,
#> #   DuplicateKeyGroups_Right <int>, DuplicateKeyGroups_Merged <int>,
#> #   DuplicateKeyGroups <int>, UnresolvedDupVars <int>,
#> #   NewUnresolvedDupVars <int>, InheritedUnresolvedDupVars <int>, …
```

## Check the expected relationship

To see what happens if the study expects a single lab record for each
participant, repeat the join with
`expected_relationship = "many-to-one"`.

``` r

m_declared <- Merge_SafeMerge(
  df_Baseline,
  df_Labs,
  by = "id",
  name = "pbc, declared as many-to-one",
  expected_relationship = "many-to-one"
)

m_declared$log[, c(
  "ExpectedRelationship", "DetectedRelationship",
  "RelationshipMatchesExpected"
)]
#> # A tibble: 1 × 3
#>   ExpectedRelationship DetectedRelationship RelationshipMatchesExpected
#>   <chr>                <chr>                <lgl>                      
#> 1 many-to-one          one-to-many          FALSE
```

The detected relationship is one-to-many. A baseline participant can
have multiple laboratory visits. If you need one row per person, use the
closest-time example above and check that the selected visit is within
the time window allowed by the study.

## Reproducibility
