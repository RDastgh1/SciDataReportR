# Pair participants and calculate follow-up minus baseline

Shared by the metabolite and protein workflows. Only participants with a
recorded, consistent group at both visits are included. Duplicate ID and
visit combinations stop the calculation. No statistical tests are run.

## Usage

``` r
PrepareVisitChanges(
  data,
  id_var,
  visit_var,
  group_var,
  feature_vars,
  baseline,
  followup
)
```

## Arguments

- data:

  Long data with one row per participant and visit.

- id_var, visit_var, group_var:

  Identifier, visit, and group column names.

- feature_vars:

  Numeric feature variable names. Ordered measurements use level ranks
  (1, 2, 3, ...).

- baseline, followup:

  Two distinct visit values.

## Value

A list with `Changes` (one row per eligible participant), `Audit`
(unmatched IDs, group exclusions and missing values by feature) and
`Metadata` (visit labels and direction of change).

## See also

[`FitLongitudinalMixedModels()`](https://rdastgh1.github.io/SciDataReportR/reference/FitLongitudinalMixedModels.md),
[`PlotFeatureTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureTrajectories.md),
[`InterpolateLongitudinalData()`](https://rdastgh1.github.io/SciDataReportR/reference/InterpolateLongitudinalData.md),
[`RCI_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/RCI_CreateObject.md)

## Examples

``` r
df_Visits <- expand.grid(ID = 1:12, Visit = 0:3)
df_Visits$Pulse <- 70 + 4 * sin(df_Visits$ID) + df_Visits$Visit
df_Visits$Group <- ifelse(df_Visits$ID <= 6, "Control", "Case")
fit <- PrepareVisitChanges(df_Visits, "ID", "Visit", "Group", "Pulse", 0, 3)
fit$Audit
#> $MissingIDRows
#> [1] 0
#> 
#> $DuplicateKeyRows
#> [1] 0
#> 
#> $MissingVisitRows
#> [1] 0
#> 
#> $OtherVisitRows
#> [1] 24
#> 
#> $BaselineOnlyIDs
#> character(0)
#> 
#> $FollowupOnlyIDs
#> character(0)
#> 
#> $MissingGroupIDs
#> character(0)
#> 
#> $InconsistentGroupIDs
#> character(0)
#> 
#> $CompleteParticipantPairs
#> [1] 12
#> 
#> $EligibleParticipantPairs
#> [1] 12
#> 
#> $FeatureMissingness
#>   Feature EligiblePairs MissingBaseline MissingFollowup CompletePairs
#> 1   Pulse            12               0               0            12
#> 
fit$Changes
#>    ID   Group Pulse
#> 1   1 Control     3
#> 2   2 Control     3
#> 3   3 Control     3
#> 4   4 Control     3
#> 5   5 Control     3
#> 6   6 Control     3
#> 7   7    Case     3
#> 8   8    Case     3
#> 9   9    Case     3
#> 10 10    Case     3
#> 11 11    Case     3
#> 12 12    Case     3
```
