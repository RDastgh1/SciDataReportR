# Project standardized scores onto new data using external parameters

Express new measurements relative to a reference sample. For example,
fit
[`ZScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_CreateObject.md)
in controls and apply those parameters to participants with impairment.
A score of 1 is one reference SD above the reference mean when centering
and scaling are enabled.

## Usage

``` r
ZScore_Project(
  data,
  variables = NULL,
  parameters,
  ParameterInputType = c("df_parameter", "ZScoreObj", "ExternalDataframe"),
  names_prefix = "Z_",
  RetainLabels = TRUE,
  RenameLabels = TRUE,
  center = TRUE,
  scale = TRUE,
  df = lifecycle::deprecated(),
  ReturnCombinedData = TRUE
)
```

## Arguments

- data:

  Data frame on which to project scores.

- variables:

  Character vector; if NULL, project onto all variables for which
  parameters exist and that are present in df.

- parameters:

  Source of parameters, interpreted by ParameterInputType:

  - "df_parameter": a data frame with cols Variable, N, Mean, SD

  - "ZScoreObj": output object from ZScore_CreateObject()

  - "ExternalDataframe": a raw reference data frame; parameters are
    estimated via ZScore_CreateObject() on that frame.

- ParameterInputType:

  Use `"ZScoreObj"` for the complete output of
  [`ZScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_CreateObject.md),
  `"df_parameter"` for a parameter table or `"ExternalDataframe"` to
  estimate parameters from a separate dataset.

- names_prefix:

  Supply a prefix to rename the projected scores. Otherwise, use the
  fitted score names when available, or `"Z_"`.

- RetainLabels:

  Logical; if TRUE and Hmisc available, copy labels from df to new
  variables.

- RenameLabels:

  Logical; if TRUE, prefix labels the same way as names.

- center:

  Logical; used when ParameterInputType is "df_parameter" or
  "ExternalDataframe". Ignored for "ZScoreObj" (it uses stored flags).

- scale:

  Logical; same logic as `center`.

- df:

  **Deprecated** (since 19.15.0). Use `data` instead.

- ReturnCombinedData:

  Set to `FALSE` to omit the original data and return only the scores
  and their settings. The default is `TRUE`.

## Value

List with same structure as ZScore_CreateObject():

- `Scores` and `ZScores` contain the calculated scores.

- `ScoreNames` gives the column names in variable order. If a name is
  already in use, a suffix such as `_2` or `_3` is added.

- `CombinedData` and `DataWithZ` contain the original data with the
  scores appended. Both are `NULL` when `ReturnCombinedData = FALSE`.

- `NamesPrefix` records the prefix used for the scores.

- Parameters: parameter data frame actually used for projection

- Center, Scale: flags used

## See also

[`ZScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_CreateObject.md),
[`PlotZScore()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotZScore.md)

## Examples

``` r
df_Visit <- data.frame(CRP = c(2, 4, 6, NA), Z_CRP = 1:4)
reference <- ZScore_CreateObject(df_Visit, "CRP")
scores <- ZScore_Project(data.frame(CRP = c(4, 8)), parameters = reference,
  ParameterInputType = "ZScoreObj")
scores$ScoreNames
#> [1] "Z_CRP_2"
scores$CombinedData
#>   CRP Z_CRP_2
#> 1   4       0
#> 2   8       2

library(dplyr)

data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

vars_Biomarkers <- c("AXL", "Adiponectin")
reference <- ZScore_CreateObject(
  data = df_All %>% dplyr::filter(Diagnosis == "Control"),
  variables = vars_Biomarkers
)
projected <- ZScore_Project(
  data = df_All %>% dplyr::filter(Diagnosis == "Impaired"),
  parameters = reference, ParameterInputType = "ZScoreObj"
)
projected$Parameters
#>                Variable   N       Mean        SD
#> AXL                 AXL 242  0.2813625 0.4614751
#> Adiponectin Adiponectin 242 -5.2644485 0.6512995
head(projected$ZScores)
#>        Z_AXL Z_Adiponectin
#> 1 -1.0915510    0.06616335
#> 2  0.3643257   -0.47337012
#> 3  0.1843423    0.65032439
#> 4  0.1843423    1.63479838
#> 5 -0.6532606   -1.38395534
#> 6  0.7071203    1.63479838
```
