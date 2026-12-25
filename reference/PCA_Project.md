# Project PCA scores onto new data

Apply a fitted PCA solution to new observations. Use the full
[`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md)
result to reuse the training means, scales and scoring weights. Set
`require_all_vars = TRUE` when every fitted feature must be present.

## Usage

``` r
PCA_Project(
  data,
  variables = NULL,
  PCAInput,
  InputType = c("PCAObj", "LoadingTable"),
  center = TRUE,
  scale = TRUE,
  Data = lifecycle::deprecated(),
  require_all_vars = FALSE,
  ReturnCombinedData = TRUE,
  VarsToReduce = lifecycle::deprecated()
)
```

## Arguments

- data:

  Data frame on which to project PCA scores. Fitted objects retain the
  training ranks for ordered levels. With a loading table, supply
  ordered factors with the same levels in the same order as the training
  data.

- variables:

  Optional character vector of variable names to use. If NULL, uses all
  variables that appear in both Data and the PCA solution.

- PCAInput:

  Either:

  - the full object returned by PCA_CreateObject (when InputType =
    "PCAObj"), or

  - a loading table like PCA_CreateObject()\$LoadingTable (when
    InputType = "LoadingTable").

- InputType:

  `"PCAObj"` uses the stored scoring information. `"LoadingTable"` uses
  loadings and calculates any requested centering and scaling from the
  new data. Scores from the two paths can differ.

- center:

  Logical; only used when InputType is "LoadingTable". For "PCAObj", the
  centering choice is taken from PCAInput\$ScaleParams\$center and this
  argument is ignored (with a warning if it conflicts).

- scale:

  Logical; only used when InputType is "LoadingTable". For "PCAObj", the
  scaling choice is taken from PCAInput\$ScaleParams\$scale and this
  argument is ignored (with a warning if it conflicts).

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- require_all_vars:

  If `TRUE`, require every fitted PCA variable for projection and reject
  nonnumeric variables. The default `FALSE` retains the historical
  partial-variable behavior.

- ReturnCombinedData:

  If TRUE, append scores to the original data in input order.
  Projections use the fitted score names. Excluded rows retain NA
  scores. If a column already exists, the score gets a suffix such as
  `_2`. See `ScoreNames`. FALSE leaves `CombinedData` NULL and keeps the
  scores and fitted model.

- VarsToReduce:

  Deprecated. Use `variables`.

## Value

A list with:

- Scores:

  Data frame of projected PCA scores.

- CombinedData:

  Original Data with scores appended as new columns.

- LoadingsUsed:

  Matrix of loadings used for projection.

- PCAObj:

  PCA object used (if InputType is "PCAObj"), otherwise NULL.

- VarsUsed:

  Variables used from Data for projection.

- Center:

  Logical flag indicating whether centering was applied for projection.

- Scale:

  Logical flag indicating whether scaling was applied for projection.

## See also

[`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md),
[`PCA_Plot()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Plot.md),
[`PCA_ExtractComponentSummary()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_ExtractComponentSummary.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Lipids <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
PCA <- PCA_CreateObject(df_All, variables = vars_Lipids, rotate = "varimax")

# Before scoring a follow-up visit, check that projecting the original
# measurements reproduces each participant's baseline scores.
projected <- PCA_Project(df_All, PCAInput = PCA, require_all_vars = TRUE)
all.equal(PCA$CombinedData[PCA$ScoreNames],
          projected$CombinedData[projected$ScoreNames], tolerance = 1e-8)
#> [1] TRUE
```
