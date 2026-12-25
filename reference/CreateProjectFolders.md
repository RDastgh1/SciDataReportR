# Create Project Folder Structure

Create a project folder structure with the following directories:

- Data/

  - Raw/

  - Clean/

- Scripts/

- Reports/

## Usage

``` r
CreateProjectFolders(base_path = ".")
```

## Arguments

- base_path:

  A character string specifying the base directory where the folders
  should be created. Defaults to the current working directory.

## Value

A message indicating that the project structure has been created
successfully.

## See also

[`use_GetStartedScript()`](https://rdastgh1.github.io/SciDataReportR/reference/use_GetStartedScript.md),
[`use_EDATemplate()`](https://rdastgh1.github.io/SciDataReportR/reference/use_EDATemplate.md),
[`KeepEnv()`](https://rdastgh1.github.io/SciDataReportR/reference/KeepEnv.md)

## Examples

``` r
# Create the folders in a temporary project
path_Project <- tempfile()
dir.create(path_Project)
CreateProjectFolders(path_Project)
#> Project folders created successfully!
list.dirs(path_Project, recursive = FALSE)
#> [1] "/tmp/Rtmpumk4Af/file283a690d8d32/Data"   
#> [2] "/tmp/Rtmpumk4Af/file283a690d8d32/Reports"
#> [3] "/tmp/Rtmpumk4Af/file283a690d8d32/Scripts"
```
