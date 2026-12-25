# Add a new variable to a codebook

Adds one or more variable entries to a codebook while preserving its
existing schema. In addition to the standard codebook fields, named
values supplied through `...` populate user-defined columns. A new named
`...` column is added to the codebook (with `NA` for existing rows) and
produces a warning.

## Usage

``` r
Codebook_AddVariable(
  codebook,
  VariableName,
  VariableLabel = NA,
  VariableType = NA,
  VariableCategory = NA,
  VariableRecode = NA,
  VariableCode = NA,
  VariableExclude = NA,
  VariableNotes = NA,
  CB = lifecycle::deprecated(),
  WarnNewValues = TRUE,
  ...
)
```

## Arguments

- codebook:

  A data frame representing the codebook. It must contain a `Variable`
  column.

- VariableName:

  One or more unique, non-missing, non-empty character names that do not
  already appear in `codebook$Variable`.

- VariableLabel:

  Labels; each `NA` defaults to its corresponding name.

- VariableType:

  Values for the `Type` column.

- VariableCategory:

  Values for the `Category` column.

- VariableRecode:

  Values for the `Recode` column.

- VariableCode:

  Values for the `Code` column.

- VariableExclude:

  Values for the `Exclude` column.

- VariableNotes:

  Values for the `Notes` column.

- CB:

  **Deprecated** (since 19.15.0). Use `codebook` instead.

- WarnNewValues:

  Whether to warn about values not previously seen in an existing
  column. Type and class mismatch warnings remain enabled.

- ...:

  Named atomic values for user-defined codebook columns. Names matching
  existing columns populate them. New names create a column and warn.
  Standard fields (`Variable`, `Label`, `Type`, `Category`, `Recode`,
  `Code`, `Exclude`, and `Notes`) must be supplied through their
  corresponding formal arguments.

## Value

A data frame representing the updated codebook with the new variable
added.

## Details

The function uses the supplied codebook as the source of truth for coded
metadata. For every supplied field except `Variable`, `Label`, and
`Notes`, it warns when a non-missing value has not previously appeared
in that column or has a different storage type. Set
`WarnNewValues = FALSE` to suppress only the unseen-value warnings.
Warnings are advisory, and R may promote column types. Metadata
arguments and named `...` values must have length one or the length of
`VariableName`; length-one values are recycled.

## See also

[`Codebook_Update()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_Update.md),
[`Codebook_CreateTemplate()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_CreateTemplate.md)

## Examples

``` r
# \donttest{
# An existing codebook, including the user-defined `Domain` column
codebook <- data.frame(
  Variable = c("sex", "visit", "bmi"),
  Label = c("Sex assigned at birth", "Study visit", "Body mass index (kg/m^2)"),
  Type = c("Categorical", "Categorical", "Double"),
  Category = c("Demographics", "Design", "Anthropometry"),
  Recode = c(1, 0, 0),
  Code = c("0 = Female; 1 = Male", "1 = Baseline; 2 = Follow-up", NA),
  Exclude = c(FALSE, FALSE, FALSE),
  Notes = NA_character_,
  Domain = c("Clinical", "Study", "Clinical")
)

# Each call returns the updated codebook, so entries chain
codebook <- Codebook_AddVariable(
  codebook, "age", "Age at enrollment", "Double", "Demographics",
  Domain = "Clinical"
)

spec <- tibble::tribble(
  ~Variable, ~Label, ~Type, ~Units,
  "sleep_hours", "Sleep duration", "Double", "hours",
  "sleep_latency", "Sleep latency", "Double", "minutes",
  "sleep_score", "Sleep score", "Double", "points"
)
codebook <- Codebook_AddVariable(
  codebook, spec$Variable, spec$Label, spec$Type, "Sleep",
  WarnNewValues = FALSE, Units = spec$Units
)
#> Warning: `Units` is not an existing codebook column; adding it with NA for existing rows.

# `Source` is a new column: created with a warning, back-filled with NA
codebook <- Codebook_AddVariable(
  codebook, "site", "Enrolling site", "Categorical", "Design",
  Source = "REDCap"
)
#> Warning: `Source` is not an existing codebook column; adding it with NA for existing rows.

# Kept, but warned about: they conflict with the established schema
codebook <- Codebook_AddVariable(
  codebook, "participant_id", "Participant identifier",
  VariableRecode = 4, VariableExclude = 3
)
#> Warning: `Recode` has not previously appeared in this column.
#> Warning: `Exclude` has not previously appeared in this column and has a different storage type or class from existing values.

# Temporal meaning belongs in Type. Additional parsing fields use ...;
# the existing schema warnings still apply when these columns/values are new.
# codebook <- Codebook_AddVariable(codebook, "task_duration", "Task duration",
#   VariableType = "duration", TimeUnit = "secs")
# codebook <- Codebook_AddVariable(codebook, "assessment_clock", "Assessment clock",
#   VariableType = "clock", TimeFormat = "HMS")

# The result as a formatted table
FreezeTableHeader(codebook, height = "320px", full_width = TRUE)
#> <div style="border: 1px solid #ddd; padding: 0;overflow-y: scroll; height:320px; "><table class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Variable </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Label </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Type </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Category </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> Recode </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Code </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> Exclude </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Notes </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Domain </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Units </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Source </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> sex </td>
#>    <td style="text-align:left;"> Sex assigned at birth </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> Demographics </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:left;"> 0 = Female; 1 = Male </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Clinical </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> visit </td>
#>    <td style="text-align:left;"> Study visit </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> Design </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> 1 = Baseline; 2 = Follow-up </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Study </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> bmi </td>
#>    <td style="text-align:left;"> Body mass index (kg/m^2) </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Anthropometry </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Clinical </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> Age at enrollment </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Demographics </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Clinical </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> sleep_hours </td>
#>    <td style="text-align:left;"> Sleep duration </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Sleep </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> hours </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> sleep_latency </td>
#>    <td style="text-align:left;"> Sleep latency </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Sleep </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> minutes </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> sleep_score </td>
#>    <td style="text-align:left;"> Sleep score </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Sleep </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> points </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> site </td>
#>    <td style="text-align:left;"> Enrolling site </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> Design </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> REDCap </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> participant_id </td>
#>    <td style="text-align:left;"> Participant identifier </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#> </tbody>
#> </table></div>
# }
```
