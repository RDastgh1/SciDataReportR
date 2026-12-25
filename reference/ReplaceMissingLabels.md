# Fill in missing variable labels

Use the column name when a variable label is missing, empty or contains
only spaces. Existing labels are retained.

## Usage

``` r
ReplaceMissingLabels(data, df = lifecycle::deprecated())
```

## Arguments

- data:

  A data frame.

- df:

  **Deprecated** (since 19.15.0). Use `data` instead.

## Value

The data frame with variable labels added where needed.

## See also

[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)

## Examples

``` r
df_Visits <- data.frame(age = c(52, 61, 77), bmi = c(24, 30, 22), smoker = c(0, 1, 0))
labelled::var_label(df_Visits$age) <- "Age (years)"
labelled::var_label(df_Visits$bmi) <- ""

df_Labelled <- ReplaceMissingLabels(df_Visits)
labelled::var_label(df_Labelled)
#> $age
#> [1] "Age (years)"
#> 
#> $bmi
#> [1] "bmi"
#> 
#> $smoker
#> [1] "smoker"
#> 
```
