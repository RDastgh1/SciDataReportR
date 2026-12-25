# Apply reference medians and median absolute deviations to new observations

Use the same reference scale at each visit. A change from baseline can
disappear if each visit is centered on its own median.

## Usage

``` r
MScore_Project(data, parameters, ReturnCombinedData = TRUE)
```

## Arguments

- data:

  Data frame containing the original measurement columns.

- parameters:

  A fitted
  [`MScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/MScore_CreateObject.md)
  result. The original centering, scaling and ordered level ranks are
  reused.

- ReturnCombinedData:

  Append the score columns to the original data. Set to FALSE to return
  just the scores and their settings.

## Value

An MScoreObj with Scores, MScores, ScoreNames, Parameters and the fitted
settings. CombinedData and DataWithM preserve input rows and are NULL if
not requested. Parameters describes the reference sample. A zero or
missing reference MAD gives missing scores when scaling.

## See also

[`ZScore_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_Project.md)

## Examples

``` r
df_Baseline <- data.frame(Ab_42 = c(10, 11, 12, 13, 14))
df_FollowUp <- data.frame(Ab_42 = c(9, 10, 11, 12, 13))
reference <- MScore_CreateObject(df_Baseline, "Ab_42")
follow_up <- MScore_Project(df_FollowUp, parameters = reference)
# A value of 12 is at the baseline median at either visit.
follow_up$CombinedData
#>   Ab_42    M_Ab_42
#> 1     9 -2.0234723
#> 2    10 -1.3489815
#> 3    11 -0.6744908
#> 4    12  0.0000000
#> 5    13  0.6744908
```
