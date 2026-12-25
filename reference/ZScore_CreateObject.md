# Calculate z-scores and save the mean and SD for each variable

By default, subtract the sample mean and divide by the sample SD.
Missing values are excluded separately for each variable.

## Usage

``` r
ZScore_CreateObject(
  data,
  variables = NULL,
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

  Data frame with variables to standardize.

- variables:

  Character vector of variable names. If NULL, uses
  SciDataReportR::GetNumVars(df). Ordered factors selected here use
  level ranks (1, 2, 3, ...).

- names_prefix:

  Prefix to prepend to variable names (default "Z\_").

- RetainLabels:

  Logical; if TRUE and Hmisc is available, copy labels.

- RenameLabels:

  Logical; if TRUE, apply the same prefix to labels.

- center:

  Logical; if TRUE, subtract the mean.

- scale:

  Logical; if TRUE, divide by the SD.

- df:

  **Deprecated** (since 19.15.0). Use `data` instead.

- ReturnCombinedData:

  Set to `FALSE` to omit the original data and return only the scores
  and their settings. The default is `TRUE`.

## Value

An object of class "ZScoreObj", a list with:

- `Scores` and `ZScores` contain the calculated scores.

- `ScoreNames` gives the column names in variable order. If a name is
  already in use, a suffix such as `_2` or `_3` is added.

- `CombinedData` and `DataWithZ` contain the original data with the
  scores appended. Both are `NULL` when `ReturnCombinedData = FALSE`.

- `NamesPrefix` records the prefix used for the scores.

- Parameters: data frame with Variable, N, Mean, SD

- Center: logical flag used

- Scale: logical flag used

## Details

\$\$z_i = \frac{x_i - \bar{x}}{s}\$\$

Set `center = FALSE` to skip centering or `scale = FALSE` to skip
scaling. To express follow-up measurements relative to baseline,
calculate the parameters at baseline and pass the result to
[`ZScore_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_Project.md).
Standardizing each visit separately centers each visit at zero.

## See also

[`ZScore_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_Project.md)
to apply stored parameters to new data, and
[`NormativeTScore_CreateModel()`](https://rdastgh1.github.io/SciDataReportR/reference/NormativeTScore_CreateModel.md)
when the reference values should also be adjusted for covariates such as
age or education.

## Examples

``` r
df_Visit <- data.frame(CRP = c(2, 4, 6, NA), Z_CRP = 1:4)
scores <- ZScore_CreateObject(df_Visit, "CRP")
scores$ScoreNames
#> [1] "Z_CRP_2"
scores$CombinedData
#>   CRP Z_CRP Z_CRP_2
#> 1   2     1      -1
#> 2   4     2       0
#> 3   6     3       1
#> 4  NA     4      NA

# \donttest{
data(SampleData)
data(SampleVariableTypes)

df_Labelled <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("AXL", "Adiponectin", "Ferritin", "MMP7", "tau", "p_tau")

z_obj <- ZScore_CreateObject(df_Labelled, variables = vars_Biomarkers)

# The stored centering and scaling constants
FreezeTableHeader(z_obj$Parameters, full_width = TRUE)
#> <style>.cell-output-display:has(> table[data-sdr-sticky]) {overflow:visible !important;}table[data-sdr-sticky] {overflow-wrap:anywhere;}table[data-sdr-sticky] thead th {z-index:2;}</style>
#> <table data-sdr-sticky="page" class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th style="text-align:left;position: sticky; top:0; background-color: white;">   </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Variable </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> N </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> Mean </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> SD </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> AXL </td>
#>    <td style="text-align:left;"> AXL </td>
#>    <td style="text-align:right;"> 333 </td>
#>    <td style="text-align:right;"> 0.2983136 </td>
#>    <td style="text-align:right;"> 0.4488683 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Adiponectin </td>
#>    <td style="text-align:left;"> Adiponectin </td>
#>    <td style="text-align:right;"> 333 </td>
#>    <td style="text-align:right;"> -5.2200032 </td>
#>    <td style="text-align:right;"> 0.6654865 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Ferritin </td>
#>    <td style="text-align:left;"> Ferritin </td>
#>    <td style="text-align:right;"> 333 </td>
#>    <td style="text-align:right;"> 2.7531741 </td>
#>    <td style="text-align:right;"> 0.7843400 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:right;"> 333 </td>
#>    <td style="text-align:right;"> -3.8341178 </td>
#>    <td style="text-align:right;"> 1.5534334 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> tau </td>
#>    <td style="text-align:left;"> tau </td>
#>    <td style="text-align:right;"> 233 </td>
#>    <td style="text-align:right;"> 5.7442965 </td>
#>    <td style="text-align:right;"> 0.5563591 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> p_tau </td>
#>    <td style="text-align:left;"> p_tau </td>
#>    <td style="text-align:right;"> 333 </td>
#>    <td style="text-align:right;"> 4.0403935 </td>
#>    <td style="text-align:right;"> 0.4648403 </td>
#>   </tr>
#> </tbody>
#> </table>

# Before standardizing: each biomarker has its own measurement scale.
PlotContinuousDistributions(
  df_Labelled, variables = vars_Biomarkers, ncol = 3
)
#> Warning: Removed 100 rows containing non-finite outside the scale range
#> (`stat_half_ydensity()`).
#> Warning: Removed 100 rows containing non-finite outside the scale range
#> (`stat_boxplot()`).
#> Warning: Removed 100 rows containing missing values or values outside the scale range
#> (`geom_point_sorted()`).


# After standardizing: every variable shares the same SD scale.
PlotContinuousDistributions(
  z_obj$ZScores, variables = names(z_obj$ZScores), ncol = 3
)
#> Warning: Removed 100 rows containing non-finite outside the scale range
#> (`stat_half_ydensity()`).
#> Warning: Removed 100 rows containing non-finite outside the scale range
#> (`stat_boxplot()`).
#> Warning: Removed 100 rows containing missing values or values outside the scale range
#> (`geom_point_sorted()`).


# Split the cohort and score the second half two different ways
set.seed(11)
rows_Train <- sample(nrow(df_Labelled), floor(nrow(df_Labelled) / 2))
df_Train <- df_Labelled[rows_Train, ]
df_New <- df_Labelled[-rows_Train, ]

z_Train <- ZScore_CreateObject(df_Train, variables = vars_Biomarkers)

# Right: apply the frozen training parameters
z_Projected <- ZScore_Project(
  df_New,
  variables = vars_Biomarkers,
  parameters = z_Train,
  ParameterInputType = "ZScoreObj"
)

# Wrong: re-standardize the new data against itself
z_Restandardized <- ZScore_CreateObject(df_New, variables = vars_Biomarkers)

df_Compare <- data.frame(
  Variable = vars_Biomarkers,
  TrainingMean = round(z_Train$Parameters$Mean, 3),
  TrainingSD = round(z_Train$Parameters$SD, 3),
  Projected = round(vapply(
    z_Projected$ZScores, function(x) mean(as.numeric(x), na.rm = TRUE),
    numeric(1)
  ), 3),
  Restandardized = round(vapply(
    z_Restandardized$ZScores, function(x) mean(as.numeric(x), na.rm = TRUE),
    numeric(1)
  ), 3),
  row.names = NULL
)

# Every `Restandardized` mean is 0 by construction
FreezeTableHeader(df_Compare, full_width = TRUE)
#> <style>.cell-output-display:has(> table[data-sdr-sticky]) {overflow:visible !important;}table[data-sdr-sticky] {overflow-wrap:anywhere;}table[data-sdr-sticky] thead th {z-index:2;}</style>
#> <table data-sdr-sticky="page" class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Variable </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> TrainingMean </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> TrainingSD </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> Projected </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> Restandardized </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> AXL </td>
#>    <td style="text-align:right;"> 0.289 </td>
#>    <td style="text-align:right;"> 0.443 </td>
#>    <td style="text-align:right;"> 0.044 </td>
#>    <td style="text-align:right;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Adiponectin </td>
#>    <td style="text-align:right;"> -5.243 </td>
#>    <td style="text-align:right;"> 0.654 </td>
#>    <td style="text-align:right;"> 0.072 </td>
#>    <td style="text-align:right;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Ferritin </td>
#>    <td style="text-align:right;"> 2.767 </td>
#>    <td style="text-align:right;"> 0.803 </td>
#>    <td style="text-align:right;"> -0.035 </td>
#>    <td style="text-align:right;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:right;"> -3.827 </td>
#>    <td style="text-align:right;"> 1.497 </td>
#>    <td style="text-align:right;"> -0.009 </td>
#>    <td style="text-align:right;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> tau </td>
#>    <td style="text-align:right;"> 5.730 </td>
#>    <td style="text-align:right;"> 0.560 </td>
#>    <td style="text-align:right;"> 0.052 </td>
#>    <td style="text-align:right;"> 0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> p_tau </td>
#>    <td style="text-align:right;"> 4.021 </td>
#>    <td style="text-align:right;"> 0.433 </td>
#>    <td style="text-align:right;"> 0.090 </td>
#>    <td style="text-align:right;"> 0 </td>
#>   </tr>
#> </tbody>
#> </table>
# }
```
