# Calculate robust M-scores for numeric variables

Calculate median/MAD-based M-scores for selected numeric variables and
return both the transformed data and the parameters needed to review or
reuse the transformation.

## Usage

``` r
MScore_CreateObject(
  data,
  variables = NULL,
  names_prefix = "M_",
  RetainLabels = TRUE,
  RenameLabels = TRUE,
  center = TRUE,
  scale = TRUE,
  constant = 1.4826,
  df = lifecycle::deprecated(),
  ReturnCombinedData = TRUE
)
```

## Arguments

- data:

  A data frame.

- variables:

  Character vector of numeric variables to transform. If `NULL`, numeric
  variables are detected with
  [`GetNumVars()`](https://rdastgh1.github.io/SciDataReportR/reference/VariableSelection.md).
  Ordered factors selected here use level ranks (1, 2, 3, ...).

- names_prefix:

  Prefix for generated M-score columns.

- RetainLabels:

  Logical; keep variable labels when possible.

- RenameLabels:

  Logical; rename generated labels when labels are retained.

- center:

  Logical; subtract the median before scaling.

- scale:

  Logical; divide by the median absolute deviation.

- constant:

  Scaling constant passed to
  [`stats::mad()`](https://rdrr.io/r/stats/mad.html).

- df:

  **Deprecated** (since 19.15.0). Use `data` instead.

- ReturnCombinedData:

  Set to `FALSE` to omit the original data and return only the scores
  and their settings. The default is `TRUE`.

## Value

An object of class `"MScoreObj"`, a list with:

- `Scores` and `MScores` contain the calculated scores.

- `ScoreNames` gives the column names in variable order. If a name is
  already in use, a suffix such as `_2` or `_3` is added.

- `CombinedData` and `DataWithM` contain the original data with the
  scores appended. Both are `NULL` when `ReturnCombinedData = FALSE`.

- `NamesPrefix` records the prefix used for the scores.

- `Parameters`: data frame with `Variable`, `N`, `Median`, and `MAD`

- `Center`: logical flag used

- `Scale`: logical flag used

- `Constant`: MAD scaling constant used

## See also

[`MScore_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/MScore_Project.md),
[`ZScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_CreateObject.md),
[`PlotZScore()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotZScore.md)

## Examples

``` r
df_Visit <- data.frame(CRP = c(2, 4, 6, NA), M_CRP = 1:4)
scores <- MScore_CreateObject(df_Visit, "CRP")
scores$ScoreNames
#> [1] "M_CRP_2"
scores$CombinedData
#>   CRP M_CRP    M_CRP_2
#> 1   2     1 -0.6744908
#> 2   4     2  0.0000000
#> 3   6     3  0.6744908
#> 4  NA     4         NA

data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("AXL", "Adiponectin", "Apolipoprotein_A1")

scores <- MScore_CreateObject(df_All, variables = vars_Biomarkers)
head(scores$MScores)
#>        M_AXL M_Adiponectin M_Apolipoprotein_A1
#> 1  1.7201622    -0.2119442           0.1623045
#> 2  0.8472810     0.3063388           1.0119279
#> 3 -0.8950069    -0.8973003          -0.5130988
#> 4  0.8472810     0.1608407          -1.3815586
#> 5 -0.1881174     0.6744908           1.7815014
#> 6 -1.0571006     0.0000000           0.1623045
```
