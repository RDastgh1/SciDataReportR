# Select numeric, categorical and binary variables

Use these functions after
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
to select variables by their class in the recoded data.

## Usage

``` r
GetNumVars(data, Ordinal = FALSE, DataFrame = lifecycle::deprecated())

GetCatVars(data, Ordinal = TRUE, DataFrame = lifecycle::deprecated())

GetBinaryVars(
  data,
  Ordinal = TRUE,
  Revalued = TRUE,
  DataFrame = lifecycle::deprecated(),
  count_missing = FALSE
)
```

## Arguments

- data:

  Data frame to check.

- Ordinal:

  Include ordered factors. Defaults to `FALSE` for `GetNumVars()` and
  `TRUE` for `GetCatVars()` and `GetBinaryVars()`.

- DataFrame:

  Deprecated. Use `data`.

- Revalued:

  With `TRUE`, `GetBinaryVars()` selects factors with two levels,
  including unused levels. With `FALSE`, it checks all columns for
  exactly two distinct observed values and ignores `Ordinal`.

- count_missing:

  For raw data only. Set `TRUE` to count missingness as a separate value
  as in earlier versions. By default 0, 1 and NA are binary, whereas 1,
  1 and NA are constant.

## Value

A character vector of column names in data order.

## Details

`GetNumVars()` selects numeric columns, including numeric IDs and 0/1
codes. `GetCatVars()` selects factors. A two-level factor can appear in
both the categorical and binary lists. Setting `Ordinal = TRUE` includes
ordered factors without converting them to numbers.

## See also

[`CreateBinaryMapping()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateBinaryMapping.md)
to check the positive level for each variable.

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

vars_Numeric <- GetNumVars(df_All)
vars_Categorical <- GetCatVars(df_All)
vars_Binary <- GetBinaryVars(df_All)
head(vars_Numeric)
#> [1] "age"                             "ACE_CD143_Angiotensin_Converti" 
#> [3] "ACTH_Adrenocorticotropic_Hormon" "AXL"                            
#> [5] "Adiponectin"                     "Alpha_1_Antichymotrypsin"       
vars_Categorical
#> [1] "Diagnosis" "sex"       "Genotype" 
vars_Binary
#> [1] "Diagnosis" "sex"      

# Exclude ordered factors from the categorical variables.
GetCatVars(df_All, Ordinal = FALSE)
#> [1] "Diagnosis" "sex"       "Genotype" 
```
