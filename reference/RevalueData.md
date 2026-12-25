# Revalue Data

Apply the codebook’s missing-value codes, recodes, variable types and
labels before summarizing or modeling the data. Use
`recoded$RevaluedData` for the analysis.

## Usage

``` r
RevalueData(
  data,
  codebook,
  missingVal = -999,
  splitchar = ";",
  on_error = c("stop", "warn"),
  DatatoRevalue = lifecycle::deprecated(),
  VarTypes = lifecycle::deprecated(),
  time_types = NULL,
  time_units = NULL,
  time_formats = NULL
)
```

## Arguments

- data:

  A data.frame or tibble to be revalued.

- codebook:

  A data.frame with columns: Variable, Recode, Code, Type, Label,
  MissingCode, TimeUnit, TimeFormat. Only Variable is required.
  (Backward compatible: if MissingCode is absent/NA, will fall back to
  Missing.)

- missingVal:

  Fallback missing-value code, initially `-999`. The function checks
  `codebook$MissingCode` first, then the older `Missing` field, then
  `missingVal`.

- splitchar:

  Separator used in VarTypes\$Code between pairs (default ";").

- on_error:

  Stop at the first conversion error (the default). With `"warn"`, keep
  the original column and record the error in `errors` and
  `warninglist`. A conversion that creates missing values beyond the
  declared missing codes counts as an error.

- DatatoRevalue:

  **Deprecated** (since 19.15.0). Use `data` instead.

- VarTypes:

  **Deprecated** (since 19.15.0). Use `codebook` instead.

- time_types:

  Optional named character overrides: clock or duration. Resolve before
  codebook Type declarations, then attached scidr_type metadata.

- time_units:

  Named input-unit overrides for numeric temporal columns: secs, mins,
  hours, days, weeks (usual aliases accepted). Existing typed
  hms/difftime objects retain their own physical values and unit
  attributes.

- time_formats:

  Named text-format overrides: HMS, HM or MS. Text durations require an
  explicit format; clock text supports HMS or HM. Fractional seconds and
  signed/long durations are supported. No midnight rollover is inferred.

## Value

`RevaluedData` contains the recoded data. Check `warninglist`, `errors`
and `recodedvars` to review the conversion. `not_in_data` lists codebook
entries absent from the data. Use
`setdiff(names(df_All), SampleVariableTypes$Variable)` to check the
other direction. `TimeMetadata` records clock and duration conversions.

## Details

Codebook Type values clock and duration (case-insensitive) declare
temporal meaning; TimeUnit and TimeFormat supply parsing information.
Numeric values require units, text requires a format, and existing typed
objects retain their classes/units. Clock values must be in \[00:00,
24:00); durations may be negative or exceed one day. MissingCode is
handled before validation. Temporal conversions are atomic per column
under on_error, with failed columns unchanged in warn mode. Categorical
value-code mappings conflict with temporal conversion. Converted columns
carry scidr_type = clock/duration and provenance. TimeMetadata is
appended to the result with declarations, units, formats, status and
errors. Optional hms is needed only when constructing clock objects.
Existing other Type behaviors are unchanged. No time semantics are
inferred from names. Numeric conversions use the displayed values of a
factor. For example, a factor with levels 0 and 1 uses the codes 0
and 1. Check for values missing from the mapping and specify missing
codes before recoding.

## Checking the recodes

In
[SampleData](https://rdastgh1.github.io/SciDataReportR/reference/SampleData.md),
`sex` is coded 0/1. After recoding, check the factor levels and counts,
including missing values. Review `warninglist` for variables with
missing or invalid instructions.

## See also

[`ConvertOrdinalToNumeric()`](https://rdastgh1.github.io/SciDataReportR/reference/ConvertOrdinalToNumeric.md),
[`CreateBinaryMapping()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateBinaryMapping.md),
[`PrepSPSS()`](https://rdastgh1.github.io/SciDataReportR/reference/PrepSPSS.md),
[`ReadSciData()`](https://rdastgh1.github.io/SciDataReportR/reference/ReadSciData.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)

# Before: no labels, and sex is stored as 0/1
sjlabelled::get_label(SampleData$age)   # NULL
#> NULL
class(SampleData$sex)                    # "integer"
#> [1] "integer"

# Revalue using the codebook
revalued <- RevalueData(SampleData, SampleVariableTypes)
df_All <- revalued$RevaluedData

# After: labels attached, sex is a labelled factor
sjlabelled::get_label(df_All$age)     # "Age"
#> [1] "Age"
levels(df_All$sex)                     # "Female" "Male"
#> [1] "Female" "Male"  

# Recoded variables, and codebook entries not found in the data
revalued$recodedvars
#> [1] "sex"
revalued$not_in_data
#> [1] "Group"   "Race"    "Marital" "Height"  "Income"  "Smokes"  "Smoker" 

# \donttest{
# A side-by-side view of what changed
vars_Show <- c("Diagnosis", "age", "sex", "Genotype", "AXL")

df_Before <- utils::head(SampleData[, vars_Show], 6)
df_After <- utils::head(df_All[, vars_Show], 6)

ShowTable <- function(x, caption) {
  kableExtra::kable_styling(
    knitr::kable(x, format = "html", caption = caption, row.names = FALSE),
    bootstrap_options = c("striped", "hover", "condensed"),
    full_width = FALSE
  )
}

ShowTable(df_Before, "Before: raw codes as imported")
#> <table class="table table-striped table-hover table-condensed" style="width: auto !important; margin-left: auto; margin-right: auto;">
#> <caption>Before: raw codes as imported</caption>
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;"> Diagnosis </th>
#>    <th scope="col" style="text-align:right;"> age </th>
#>    <th scope="col" style="text-align:right;"> sex </th>
#>    <th scope="col" style="text-align:left;"> Genotype </th>
#>    <th scope="col" style="text-align:right;"> AXL </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 52 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> E3E3 </td>
#>    <td style="text-align:right;"> 1.0983867 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 61 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> E3E4 </td>
#>    <td style="text-align:right;"> 0.6832816 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 77 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:left;"> E3E4 </td>
#>    <td style="text-align:right;"> -0.1452763 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 97 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> E3E4 </td>
#>    <td style="text-align:right;"> 0.6832816 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 73 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:left;"> E3E3 </td>
#>    <td style="text-align:right;"> 0.1908902 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Impaired </td>
#>    <td style="text-align:right;"> 87 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:left;"> E4E4 </td>
#>    <td style="text-align:right;"> -0.2223611 </td>
#>   </tr>
#> </tbody>
#> </table>
ShowTable(df_After, "After: recoded and labelled")
#> <table class="table table-striped table-hover table-condensed" style="width: auto !important; margin-left: auto; margin-right: auto;">
#> <caption>After: recoded and labelled</caption>
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;"> Diagnosis </th>
#>    <th scope="col" style="text-align:right;"> age </th>
#>    <th scope="col" style="text-align:left;"> sex </th>
#>    <th scope="col" style="text-align:left;"> Genotype </th>
#>    <th scope="col" style="text-align:right;"> AXL </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 52 </td>
#>    <td style="text-align:left;"> Female </td>
#>    <td style="text-align:left;"> E3E3 </td>
#>    <td style="text-align:right;"> 1.0983867 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 61 </td>
#>    <td style="text-align:left;"> Female </td>
#>    <td style="text-align:left;"> E3E4 </td>
#>    <td style="text-align:right;"> 0.6832816 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 77 </td>
#>    <td style="text-align:left;"> Male </td>
#>    <td style="text-align:left;"> E3E4 </td>
#>    <td style="text-align:right;"> -0.1452763 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 97 </td>
#>    <td style="text-align:left;"> Female </td>
#>    <td style="text-align:left;"> E3E4 </td>
#>    <td style="text-align:right;"> 0.6832816 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 73 </td>
#>    <td style="text-align:left;"> Female </td>
#>    <td style="text-align:left;"> E3E3 </td>
#>    <td style="text-align:right;"> 0.1908902 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Impaired </td>
#>    <td style="text-align:right;"> 87 </td>
#>    <td style="text-align:left;"> Male </td>
#>    <td style="text-align:left;"> E4E4 </td>
#>    <td style="text-align:right;"> -0.2223611 </td>
#>   </tr>
#> </tbody>
#> </table>

# The labels the codebook attached
df_Labels <- data.frame(
  Variable = vars_Show,
  Label = vapply(
    vars_Show,
    function(v) {
      lab <- sjlabelled::get_label(df_All[[v]])
      if (is.null(lab) || is.na(lab)) v else lab
    },
    character(1)
  ),
  Class = vapply(vars_Show, function(v) class(df_All[[v]])[1], character(1)),
  Levels = vapply(
    vars_Show,
    function(v) {
      lv <- levels(df_All[[v]])
      if (is.null(lv)) "" else paste(lv, collapse = ", ")
    },
    character(1)
  ),
  row.names = NULL
)

FreezeTableHeader(df_Labels, full_width = TRUE)
#> <style>.cell-output-display:has(> table[data-sdr-sticky]) {overflow:visible !important;}table[data-sdr-sticky] {overflow-wrap:anywhere;}table[data-sdr-sticky] thead th {z-index:2;}</style>
#> <table data-sdr-sticky="page" class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Variable </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Label </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Class </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Levels </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> Diagnosis </td>
#>    <td style="text-align:left;"> Diagnosis </td>
#>    <td style="text-align:left;"> factor </td>
#>    <td style="text-align:left;"> Control, Impaired </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> Age </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;">  </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> sex </td>
#>    <td style="text-align:left;"> Sex </td>
#>    <td style="text-align:left;"> factor </td>
#>    <td style="text-align:left;"> Female, Male </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Genotype </td>
#>    <td style="text-align:left;"> Genotype </td>
#>    <td style="text-align:left;"> factor </td>
#>    <td style="text-align:left;"> E2E2, E2E3, E2E4, E3E3, E3E4, E4E4 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> AXL </td>
#>    <td style="text-align:left;"> AXL receptor tyrosine kinase </td>
#>    <td style="text-align:left;"> numeric </td>
#>    <td style="text-align:left;">  </td>
#>   </tr>
#> </tbody>
#> </table>

# Anything the codebook could not act on
revalued$warninglist
#> [1] "Variables listed in VarTypes but not found in data (ignored): Group, Race, Marital, Height, Income, Smokes, Smoker"
# }
```
