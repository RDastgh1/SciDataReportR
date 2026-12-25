# Project new observations onto fitted MCA dimensions

Use the category coordinates from
[`MCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/MCA_CreateObject.md)
to compare visits on the same axes. Calls the predict method for MCA
from FactoMineR. Reordering factor levels in the new data does not
change the coordinates.

## Usage

``` r
MCA_Project(data, MCAInput, ReturnCombinedData = TRUE)
```

## Arguments

- data:

  Data frame containing the original categorical variables.

- MCAInput:

  Fitted
  [`MCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/MCA_CreateObject.md)
  result with a CategoryMap. Recreate older objects that lack the map.

- ReturnCombinedData:

  Append coordinates to the new data, preserving input rows and existing
  columns. Set to FALSE to omit CombinedData.

## Value

A list with Scores (coord and cos2 matrices), ScoreNames, CombinedData,
VarsUsed and ExcludedRows (input row positions).

## Details

A missing value uses the fitted missing category if available. Otherwise
the row retains missing coordinates and a warning reports the number of
affected rows. No imputation model is fitted to the new data. An
observed category absent from the reference fit stops projection.

## Examples

``` r
df_Baseline <- data.frame(
  Fatigue = c("Yes", "No", "Yes", "No", "Yes", "No"),
  Dizziness = c("Yes", "No", "No", "Yes", "Yes", "No")
)
reference <- MCA_CreateObject(df_Baseline, c("Fatigue", "Dizziness"))
df_FollowUp <- data.frame(Fatigue = c("Yes", "No"), Dizziness = c("No", "Yes"))
follow_up <- MCA_Project(df_FollowUp, MCAInput = reference)
follow_up$CombinedData
#>   Fatigue Dizziness         Dim 1 Dim 2
#> 1     Yes        No -1.665335e-16    -1
#> 2      No       Yes  1.665335e-16     1
```
