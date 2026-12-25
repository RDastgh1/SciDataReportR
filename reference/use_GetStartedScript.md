# Use the Get Started Script Template

Copy the R script for setting up a project and creating a codebook. Run
the copied script from the project root. Put StudyData.csv in Data/Raw.
Review VariableTypesUnedited.csv and save the edited copy as
Data/Clean/VariableTypes.csv. The script also creates
Reports/EDA_Report.qmd. Missing folders are created. Existing files are
never overwritten.

## Usage

``` r
use_GetStartedScript(filename = "Scripts/script_GetStarted.R")
```

## Arguments

- filename:

  The name to save the R script as (default:
  "Scripts/script_GetStarted.R").

## Value

Invisibly returns `filename` after copying the template. Called for its
side effect of creating the script file.

## See also

[`CreateProjectFolders()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateProjectFolders.md),
[`use_EDATemplate()`](https://rdastgh1.github.io/SciDataReportR/reference/use_EDATemplate.md),
[`KeepEnv()`](https://rdastgh1.github.io/SciDataReportR/reference/KeepEnv.md)

## Examples

``` r
# \donttest{
use_GetStartedScript(filename = tempfile(fileext = ".R"))
#> Template copied to /tmp/RtmpG2MHKQ/file250b505b6551.R
# }
```
