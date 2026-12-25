# Compare two versions of a dataset

Compare two datasets by one or more keys. Review added and removed
records and variables, then check individual values. Each changed value
has its own row.

## Usage

``` r
Dataset_Compare(
  OldData,
  NewData,
  keys,
  Keys = lifecycle::deprecated(),
  interactive = FALSE,
  top_n = 10,
  return_plots = TRUE
)
```

## Arguments

- OldData:

  A data frame representing the earlier dataset version.

- NewData:

  A data frame representing the newer dataset version.

- keys:

  Character vector of key variables used to align records across the two
  datasets. Multiple keys are supported, such as
  `c("study_id", "TimePoint")`.

- Keys:

  **Deprecated** (since 19.15.0). Use `keys` instead.

- interactive:

  Set to TRUE for Plotly hover details, including sample keys and
  changed values. The default returns ggplot figures. Review the hover
  content before sharing a report.

- top_n:

  Maximum number of variables in the ranked table and plots, and number
  of examples in hover text. Defaults to 10.

- return_plots:

  Set to FALSE to skip figure creation for batch comparisons.

## Value

A list with dataset comparison results, including:

- Plots:

  Five figures named Checks, SummaryMetrics, StructureChanges,
  VariableChanges and TopChangedVariables. NULL if return_plots is
  FALSE.

- SummaryText:

  A plain-text summary of the dataset comparison.

- Summary:

  One-row tibble with core comparison metrics.

- Fingerprint:

  Tibble comparing rows, columns, and unique key combinations.

- KeyTypes:

  Tibble showing key variable classes before coercion.

- Checks:

  Tibble summarizing comparison checks and pass/warning/fail status.

- StructureChanges:

  Tibble of variables added to or removed from NewData, using normalized
  variable names.

- AddedVariables:

  Tibble of variables present in NewData but not OldData, using
  normalized variable names.

- RemovedVariables:

  Tibble of variables present in OldData but not NewData, using
  normalized variable names.

- AddedRecords:

  Tibble of key combinations present in NewData but not OldData.

- RemovedRecords:

  Tibble of key combinations present in OldData but not NewData.

- DuplicateKeys:

  List containing duplicated key rows from OldData and NewData.

- ComparisonKeys:

  List describing matching keys, compared keys, and keys excluded from
  cell comparison due to duplicate key combinations.

- NameRepairAudit:

  Tibble describing variables whose raw names differ after removing
  tibble-style `...number` suffixes.

- ComparisonVariableMap:

  Tibble mapping normalized variable names to the raw OldData and
  NewData names used for cell-level comparison.

- ClassAudit:

  Tibble comparing variable classes for common non-key variables.

- ModifiedValues:

  Long-format tibble of cell-level value changes.

- VariableChangeSummary:

  Tibble summarizing changes by variable.

- TopChangedVariables:

  Top changed variables by number of modified values.

- SuspiciousChanges:

  Tibble of high-change-rate or class-change variables.

## Details

Key variables are coerced to character internally before comparison
because IDs are often stored as numeric in one file and character in
another. The original key classes are preserved in the `KeyTypes`
output.

Variable names are also audited for common tibble/readxl name-repair
suffixes such as `...372`. These suffixes are ignored when identifying
variables added or removed, while raw variable names are still preserved
in the output.

If duplicate key combinations are detected, the function still runs, but
cell-level comparison is performed only for key combinations that are
unique in both datasets. Duplicate keys are returned separately and
flagged in `Checks`.

## Reviewing changes

Check `Checks` for duplicate keys and changes in records and variables.
`ModifiedValues` shows the old and new values for each changed cell.
`VariableChangeSummary` summarizes changes by variable. `Summary` and
`SummaryText` give the overall counts.

## References

Sievert C (2020). Interactive Web-Based Data Visualization with R,
plotly, and shiny. Chapman and Hall/CRC.
[doi:10.1201/9780429447273](https://doi.org/10.1201/9780429447273)

## See also

[`Dataset_ExploreComparison()`](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_ExploreComparison.md)

## Examples

``` r
df_Old <- data.frame(id = 1:3, Ab_42 = c(12, 11, 9))
df_New <- data.frame(id = 2:4, Ab_42 = c(11, 10, 13))
comparison <- Dataset_Compare(df_Old, df_New, keys = "id")
# The row count is unchanged. One ID left and another was added.
comparison$Plots$StructureChanges

comparison$ModifiedValues
#> # A tibble: 1 × 9
#>   id    Variable OldVariable NewVariable OldValue NewValue OldClass NewClass
#>   <chr> <chr>    <chr>       <chr>       <chr>    <chr>    <chr>    <chr>   
#> 1 3     Ab_42    Ab_42       Ab_42       9        10       numeric  numeric 
#> # ℹ 1 more variable: ChangeType <chr>

# \donttest{
data(SampleData)

# A revised extract: corrected ages, lost values, dropped rows, a new column
df_OldData <- dplyr::mutate(
  SampleData,
  ParticipantID = seq_len(nrow(SampleData)),
  .before = 1
)

set.seed(4)
df_NewData <- df_OldData
df_NewData$age[1:5] <- df_NewData$age[1:5] + 1
df_NewData$MMP7[c(2, 9, 14)] <- NA
df_NewData$NewBiomarker <- stats::rnorm(nrow(df_NewData))
df_NewData <- df_NewData[-c(3, 7), ]

comparison <- Dataset_Compare(
  OldData = df_OldData,
  NewData = df_NewData,
  keys = "ParticipantID"
)

ShowTable <- function(x, height = "300px") {
  FreezeTableHeader(x, height = height, full_width = TRUE)
}

# The traffic-light checks
ShowTable(comparison$Checks, height = "360px")
#> <div style="border: 1px solid #ddd; padding: 0;overflow-y: scroll; height:360px; "><table class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Check </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> Count </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Status </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Details </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> Key Types </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> PASS </td>
#>    <td style="text-align:left;"> Key storage classes match across dataset versions. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Duplicate Keys </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> PASS </td>
#>    <td style="text-align:left;"> No duplicate key combinations detected. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Records Added </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> PASS </td>
#>    <td style="text-align:left;"> No added records detected. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Records Removed </td>
#>    <td style="text-align:right;"> 2 </td>
#>    <td style="text-align:left;"> WARNING </td>
#>    <td style="text-align:left;"> Some key combinations are present in OldData but not NewData. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Variables Added </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:left;"> WARNING </td>
#>    <td style="text-align:left;"> NewData contains variables not present in OldData after ignoring tibble-style name-repair suffixes. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Variables Removed </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> PASS </td>
#>    <td style="text-align:left;"> No removed variables detected after ignoring tibble-style name-repair suffixes. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Name Repair Differences </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> PASS </td>
#>    <td style="text-align:left;"> No tibble-style name-repair differences detected among common variables. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Variables Skipped From Cell Comparison </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> PASS </td>
#>    <td style="text-align:left;"> No variables were skipped because of ambiguous normalized names. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Class Changes </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> PASS </td>
#>    <td style="text-align:left;"> No class changes detected among compared variables. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Values Modified </td>
#>    <td style="text-align:right;"> 7 </td>
#>    <td style="text-align:left;"> WARNING </td>
#>    <td style="text-align:left;"> At least one cell-level value changed among compared records. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Suspicious Changes </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> PASS </td>
#>    <td style="text-align:left;"> No high change-rate or class-change variables detected. </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Duplicate Keys Excluded From Cell Comparison </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> PASS </td>
#>    <td style="text-align:left;"> No duplicate matching keys were excluded from cell comparison. </td>
#>   </tr>
#> </tbody>
#> </table></div>

# The headline metrics
ShowTable(
  data.frame(
    Metric = names(comparison$Summary),
    Value = vapply(comparison$Summary, format, character(1), trim = TRUE),
    row.names = NULL
  ),
  height = "300px"
)
#> <div style="border: 1px solid #ddd; padding: 0;overflow-y: scroll; height:300px; "><table class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Metric </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Value </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> OldRows </td>
#>    <td style="text-align:left;"> 333 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> NewRows </td>
#>    <td style="text-align:left;"> 331 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> RowDifference </td>
#>    <td style="text-align:left;"> -2 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> OldColumns </td>
#>    <td style="text-align:left;"> 132 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> NewColumns </td>
#>    <td style="text-align:left;"> 133 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> ColumnDifference </td>
#>    <td style="text-align:left;"> 1 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> OldUniqueKeys </td>
#>    <td style="text-align:left;"> 333 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> NewUniqueKeys </td>
#>    <td style="text-align:left;"> 331 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MatchingKeys </td>
#>    <td style="text-align:left;"> 331 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> OldMatchRate </td>
#>    <td style="text-align:left;"> 99.4 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> NewMatchRate </td>
#>    <td style="text-align:left;"> 100 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> AddedRecords </td>
#>    <td style="text-align:left;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> RemovedRecords </td>
#>    <td style="text-align:left;"> 2 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> AddedVariables </td>
#>    <td style="text-align:left;"> 1 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> RemovedVariables </td>
#>    <td style="text-align:left;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> SchemaChangeCount </td>
#>    <td style="text-align:left;"> 1 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> NameRepairDifferences </td>
#>    <td style="text-align:left;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> VariablesSkippedFromCellComparison </td>
#>    <td style="text-align:left;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> CommonVariablesMapped </td>
#>    <td style="text-align:left;"> 131 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> CommonVariablesCompared </td>
#>    <td style="text-align:left;"> 131 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> ComparedKeys </td>
#>    <td style="text-align:left;"> 331 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> ComparedCells </td>
#>    <td style="text-align:left;"> 43361 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> DuplicateKeyGroups_Old </td>
#>    <td style="text-align:left;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> DuplicateKeyGroups_New </td>
#>    <td style="text-align:left;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> ExcludedDuplicateKeys </td>
#>    <td style="text-align:left;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> KeyTypeMismatches </td>
#>    <td style="text-align:left;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> ClassChanges </td>
#>    <td style="text-align:left;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> ModifiedValues </td>
#>    <td style="text-align:left;"> 7 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> PercentValuesModified </td>
#>    <td style="text-align:left;"> 0.016 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> VariablesChanged </td>
#>    <td style="text-align:left;"> 2 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> SuspiciousChanges </td>
#>    <td style="text-align:left;"> 0 </td>
#>   </tr>
#> </tbody>
#> </table></div>

# The individual cells that moved
ShowTable(comparison$ModifiedValues)
#> <div style="border: 1px solid #ddd; padding: 0;overflow-y: scroll; height:300px; "><table class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> ParticipantID </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Variable </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> OldVariable </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> NewVariable </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> OldValue </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> NewValue </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> OldClass </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> NewClass </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> ChangeType </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> 2 </td>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> -5.968190729 </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> Old present, New missing </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> 9 </td>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> -5.844645406 </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> Old present, New missing </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> 14 </td>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> -1.380617019 </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> Old present, New missing </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> 1 </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> 52 </td>
#>    <td style="text-align:left;"> 53 </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> Different non-missing values </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> 2 </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> 61 </td>
#>    <td style="text-align:left;"> 62 </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> Different non-missing values </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> 4 </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> 97 </td>
#>    <td style="text-align:left;"> 98 </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> Different non-missing values </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> 5 </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> 73 </td>
#>    <td style="text-align:left;"> 74 </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> Different non-missing values </td>
#>   </tr>
#> </tbody>
#> </table></div>

# A per-variable roll-up
ShowTable(comparison$VariableChangeSummary, height = "220px")
#> <div style="border: 1px solid #ddd; padding: 0;overflow-y: scroll; height:220px; "><table class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Variable </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> Changes </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> OldVariable </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> NewVariable </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> OldClass </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> NewClass </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> ClassChanged </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> NameChanged </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Compared </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> SkipReason </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> ComparedRecords </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> PercentChanged </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:right;"> 331 </td>
#>    <td style="text-align:right;"> 1.2 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:right;"> 331 </td>
#>    <td style="text-align:right;"> 0.9 </td>
#>   </tr>
#> </tbody>
#> </table></div>

# A plain-text version, for a log or an email
cat(comparison$SummaryText, sep = "\n")
#> DATASET COMPARISON SUMMARY
#> 
#> Keys:
#> ParticipantID
#> 
#> Rows:
#> Old: 333
#> New: 331
#> Difference: -2
#> 
#> Columns:
#> Old: 132
#> New: 133
#> Difference: 1
#> 
#> Unique Key Combinations:
#> Old: 333
#> New: 331
#> Matching: 331
#> Old Match Rate: 99.4%
#> New Match Rate: 100%
#> 
#> Records:
#> Added: 0
#> Removed: 2
#> 
#> Variables:
#> Added: 1
#> Removed: 0
#> Schema Change Count: 1
#> Name Repair Differences: 0
#> Variables Skipped From Cell Comparison: 0
#> Added Variables: NewBiomarker
#> Removed Variables: None
#> 
#> Key Type Mismatches:
#> None
#> 
#> Duplicate Key Groups:
#> Old: 0
#> New: 0
#> Excluded Matching Keys: 0
#> 
#> Cell-Level Changes:
#> Compared Cells: 43361
#> Modified Values: 7
#> Percent Values Modified: 0.016%
#> Variables Changed: 2
#> Most Changed Variables: age (4; 1.2%), MMP7 (3; 0.9%)
#> 
#> Suspicious Changes:
#> None
# }
```
