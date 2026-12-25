# Update an existing codebook based on a given data frame

Compare the columns in `data` with the entries in `codebook`. Check
`NewVariables`, `NotExistingVariables` and `MismatchedLabels` before
using `UpdatedCodebook`.

## Usage

``` r
Codebook_Update(
  data,
  codebook,
  RemoveMissing = TRUE,
  ReplaceLabels = FALSE,
  Dataframe = lifecycle::deprecated(),
  Codebook = lifecycle::deprecated()
)
```

## Arguments

- data:

  Data frame to check against the codebook.

- codebook:

  One row per variable. The only required column is `Variable`. Names
  must be unique and nonblank.

- RemoveMissing:

  Defaults to `TRUE`. Set `RemoveMissing = FALSE` when checking a subset
  of a larger dataset so the returned codebook retains variables outside
  the subset.

- ReplaceLabels:

  Set to `TRUE` to replace codebook labels with different labels
  attached to `data`. Unlabelled variables keep their codebook labels.
  Other columns are retained.

- Dataframe:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Codebook:

  **Deprecated** (since 19.15.0). Use `codebook` instead.

## Value

A list with the updated codebook (`UpdatedCodebook`), variables added
(`NewVariables`), variables absent from `data` (`NotExistingVariables`)
and label differences before replacement (`MismatchedLabels`).

## See also

[`Codebook_AddVariable()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_AddVariable.md),
[`Codebook_CreateTemplate()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_CreateTemplate.md),
[`VariableSelection()`](https://rdastgh1.github.io/SciDataReportR/reference/VariableSelection.md)

## Examples

``` r
library(dplyr)

data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

df_Subset <- df_All %>% dplyr::select(age, AXL)
review <- Codebook_Update(
  data = df_Subset, codebook = SampleVariableTypes,
  RemoveMissing = FALSE, ReplaceLabels = FALSE
)
review$NewVariables
#> character(0)
head(review$NotExistingVariables)
#> [1] "Diagnosis" "sex"       "Group"     "Race"      "Marital"   "Height"   
review$MismatchedLabels
#> [1] Variable  Label_old Label_new
#> <0 rows> (or 0-length row.names)
```
