# Create a Quarto report for exploratory data analysis

Start with a CSV or Excel file in Data/Raw and an edited codebook in
Data/Clean. Set `codebook: null` in the YAML for manual recoding. Set
`id` to exclude participant IDs, `group` to compare groups, and
`run_pca: true` after choosing the continuous measures. Missing folders
are created. Existing files are never overwritten.

## Usage

``` r
use_EDATemplate(filename = "Reports/EDA_Report.qmd")
```

## Arguments

- filename:

  The name to save the Quarto file as (default:
  "Reports/EDA_Report.qmd").

## Value

Invisibly returns `filename` after copying the template. Called for its
side effect of creating the report file.

## See also

[`CreateProjectFolders()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateProjectFolders.md),
[`use_GetStartedScript()`](https://rdastgh1.github.io/SciDataReportR/reference/use_GetStartedScript.md)

## Examples

``` r
# \donttest{
use_EDATemplate(filename = tempfile(fileext = ".qmd"))
#> Template copied to /tmp/Rtmp6hWeOV/file548f3c186f18.qmd
# }
```
