# Create a codebook from a data frame

Create one row per variable. Use `CSVFileName` to save the codebook as a
CSV or Excel file.

## Usage

``` r
Codebook_CreateTemplate(
  data,
  CSVFileName = NULL,
  GuessCategorical = TRUE,
  DataFrame = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame containing the variables to be summarized.

- CSVFileName:

  A string specifying the output path. Filenames ending in `.xlsx`
  (case-insensitive) are saved as Excel workbooks using the optional
  `openxlsx` package; other filenames are saved as CSV. If NULL (the
  default), no file is created.

- GuessCategorical:

  A logical variable specifying if the function should guess what
  variables are categorical based on having \<= 5 unique values

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

## Value

A data frame with the following columns:

- Variable:

  The names of the variables in the input data frame.

- Label:

  The labels of the variables, if available; otherwise, the variable
  names.

- Type:

  The data types of the variables, converted to more user-friendly
  descriptions.

- Category:

  A placeholder column for categorizing variables (default is NA).

- Recode:

  1 for variables with value labels. Otherwise NA.

- Code:

  The stored codes and their labels, if available.

- Notes:

  A placeholder column for any additional notes (default is an empty
  string).

- Exclude:

  A placeholder column for exclusion flags (default is NA).

- MissingCode:

  Missing values to recode, initially blank.

## Details

Check `Type` before running
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md).
With `GuessCategorical = TRUE`, variables with five or fewer distinct
values may be classified as categorical. Check numeric codes, ordinal
scales and continuous measures with few observations. For labelled data,
the codebook uses the stored codes and labels, including response
options that no one selected. Check the mapping before using it.

Use `Label` for tables and plot axes and `Category` to group related
variables. Enter missing-value codes in `MissingCode`. To recode a
variable, set `Recode` to `yes` and enter the mapping in `Code` (e.g.,
`0 = No; 1 = Yes`).

## See also

[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
to apply an edited template,
[`Codebook_Update()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_Update.md)
to add rows for new variables without losing existing edits, and
[`Codebook_FormattedDictionary()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_FormattedDictionary.md)
to render the finished codebook.

## Examples

``` r
# \donttest{
# A raw extract: cryptic names, a 0/1 diagnosis, 999 for missing
df_Raw <- data.frame(
  subj_id = 1:6,
  age_yrs = c(58, 61, 999, 47, 72, 66),
  sex_cd = c(0, 1, 1, 0, 1, 0),
  dx_grp = c(0, 1, 1, 0, 1, 1),
  bmi = c(29, 24, 21, 30, 18, 26),
  visit_dt = as.Date(c(
    "2024-01-05", "2024-01-11", "2024-02-02",
    "2024-02-14", "2024-03-01", "2024-03-19"
  ))
)

# Generate and inspect the template before editing it.
VarTypes <- Codebook_CreateTemplate(df_Raw)

FreezeTableHeader(VarTypes, full_width = TRUE)
#> <style>.cell-output-display:has(> table[data-sdr-sticky]) {overflow:visible !important;}table[data-sdr-sticky] {overflow-wrap:anywhere;}table[data-sdr-sticky] thead th {z-index:2;}</style>
#> <table data-sdr-sticky="page" class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th style="text-align:left;position: sticky; top:0; background-color: white;">   </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Variable </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Label </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Type </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Category </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Recode </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Code </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Notes </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Exclude </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> MissingCode </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> subj_id </td>
#>    <td style="text-align:left;"> subj_id </td>
#>    <td style="text-align:left;"> subj_id </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> age_yrs </td>
#>    <td style="text-align:left;"> age_yrs </td>
#>    <td style="text-align:left;"> age_yrs </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> sex_cd </td>
#>    <td style="text-align:left;"> sex_cd </td>
#>    <td style="text-align:left;"> sex_cd </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> dx_grp </td>
#>    <td style="text-align:left;"> dx_grp </td>
#>    <td style="text-align:left;"> dx_grp </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> bmi </td>
#>    <td style="text-align:left;"> bmi </td>
#>    <td style="text-align:left;"> bmi </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> visit_dt </td>
#>    <td style="text-align:left;"> visit_dt </td>
#>    <td style="text-align:left;"> visit_dt </td>
#>    <td style="text-align:left;"> Date </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>   </tr>
#> </tbody>
#> </table>

# Write it out for a collaborator to edit in a spreadsheet
path_Template <- file.path(tempdir(), "variable_types.csv")
Codebook_CreateTemplate(df_Raw, path_Template)
#>          Variable    Label        Type Category Recode Code Notes Exclude
#> subj_id   subj_id  subj_id      Double       NA     NA   NA            NA
#> age_yrs   age_yrs  age_yrs      Double       NA     NA   NA            NA
#> sex_cd     sex_cd   sex_cd Categorical       NA     NA   NA            NA
#> dx_grp     dx_grp   dx_grp Categorical       NA     NA   NA            NA
#> bmi           bmi      bmi      Double       NA     NA   NA            NA
#> visit_dt visit_dt visit_dt        Date       NA     NA   NA            NA
#>          MissingCode
#> subj_id             
#> age_yrs             
#> sex_cd              
#> dx_grp              
#> bmi                 
#> visit_dt            

# Use an .xlsx filename to save an Excel workbook instead
fn_TemplateExcel <- file.path(tempdir(), "variable_types.xlsx")
if (requireNamespace("openxlsx", quietly = TRUE)) {
  Codebook_CreateTemplate(df_Raw, fn_TemplateExcel)
}
#>          Variable    Label        Type Category Recode Code Notes Exclude
#> subj_id   subj_id  subj_id      Double       NA     NA   NA            NA
#> age_yrs   age_yrs  age_yrs      Double       NA     NA   NA            NA
#> sex_cd     sex_cd   sex_cd Categorical       NA     NA   NA            NA
#> dx_grp     dx_grp   dx_grp Categorical       NA     NA   NA            NA
#> bmi           bmi      bmi      Double       NA     NA   NA            NA
#> visit_dt visit_dt visit_dt        Date       NA     NA   NA            NA
#>          MissingCode
#> subj_id             
#> age_yrs             
#> sex_cd              
#> dx_grp              
#> bmi                 
#> visit_dt            

# The edits they would make, done here in code
VarTypes$Label <- c(
  "Participant ID", "Age at visit (years)", "Sex",
  "Diagnostic group", "Body mass index (kg/m^2)", "Visit date"
)
VarTypes$Recode <- c(NA, NA, "yes", "yes", NA, NA)
VarTypes$Code <- c(
  NA, NA, "0 = Female; 1 = Male", "0 = Control; 1 = Case", NA, NA
)
VarTypes$MissingCode <- c(NA, "999", NA, NA, NA, NA)
VarTypes$Category <- c(
  "Identifier", "Demographics", "Demographics",
  "Clinical", "Anthropometry", "Design"
)

# The edits take effect here
revalued <- RevalueData(df_Raw, VarTypes)
df_Labelled <- revalued$RevaluedData

FreezeTableHeader(df_Labelled, full_width = TRUE)
#> <style>.cell-output-display:has(> table[data-sdr-sticky]) {overflow:visible !important;}table[data-sdr-sticky] {overflow-wrap:anywhere;}table[data-sdr-sticky] thead th {z-index:2;}</style>
#> <table data-sdr-sticky="page" class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> subj_id </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> age_yrs </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> sex_cd </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> dx_grp </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> bmi </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> visit_dt </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 58 </td>
#>    <td style="text-align:left;"> Female </td>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 29 </td>
#>    <td style="text-align:left;"> 2024-01-05 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:right;"> 2 </td>
#>    <td style="text-align:right;"> 61 </td>
#>    <td style="text-align:left;"> Male </td>
#>    <td style="text-align:left;"> Case </td>
#>    <td style="text-align:right;"> 24 </td>
#>    <td style="text-align:left;"> 2024-01-11 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Male </td>
#>    <td style="text-align:left;"> Case </td>
#>    <td style="text-align:right;"> 21 </td>
#>    <td style="text-align:left;"> 2024-02-02 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 47 </td>
#>    <td style="text-align:left;"> Female </td>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 30 </td>
#>    <td style="text-align:left;"> 2024-02-14 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 72 </td>
#>    <td style="text-align:left;"> Male </td>
#>    <td style="text-align:left;"> Case </td>
#>    <td style="text-align:right;"> 18 </td>
#>    <td style="text-align:left;"> 2024-03-01 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:right;"> 6 </td>
#>    <td style="text-align:right;"> 66 </td>
#>    <td style="text-align:left;"> Female </td>
#>    <td style="text-align:left;"> Case </td>
#>    <td style="text-align:right;"> 26 </td>
#>    <td style="text-align:left;"> 2024-03-19 </td>
#>   </tr>
#> </tbody>
#> </table>

# The Category column now defines variable sets
vars_Demographics <- VarTypes$Variable[VarTypes$Category == "Demographics"]
vars_Demographics
#> [1] "age_yrs" "sex_cd" 
# }
```
