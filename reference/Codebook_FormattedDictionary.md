# Create a formatted data dictionary table

Display a data dictionary for the columns in `data`. Pass the recoded
dataset so the table can use its attached labels. Select columns first
to show only the variables used in a particular analysis.

## Usage

``` r
Codebook_FormattedDictionary(
  data,
  digits = 2,
  DataFrame = lifecycle::deprecated(),
  numdecimals = lifecycle::deprecated()
)
```

## Arguments

- data:

  The data frame for which the data dictionary is to be created.

- digits:

  Number of decimals to display for numeric variables (default: 2).

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

- numdecimals:

  **Deprecated** (since 19.15.0). Use `digits` instead.

## Value

A `gt` table for display. To update a codebook, review the changes
separately with
[`Codebook_Update()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_Update.md).

## Details

Requires `gt` and `codebook`. For a wide table in Quarto, set the chunk
option `#| column: screen`.

Temporal declarations use Type = clock or duration, with optional
TimeUnit (numeric input units) and TimeFormat (HMS, HM or MS for text).
These fields document temporal meaning; displaying this dictionary does
not convert data. Use RevalueData() for intake or Anomaly_Detect() for
local temporal modeling. Calendar dates/timestamps remain distinct from
clock times.

## References

`gt` formats the data dictionary.

Iannone R, Cheng J, Schloerke B, Haughton S, Hughes E, Lauer A, François
R, Seo J, Brevoort K, Roy O (2026). gt: Easily Create Presentation-Ready
Display Tables. R package version 1.4.0.
[doi:10.32614/CRAN.package.gt](https://doi.org/10.32614/CRAN.package.gt)

## See also

[`Codebook_MakeDictionary()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_MakeDictionary.md),
[`Codebook_CreateTemplate()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_CreateTemplate.md)

## Examples

``` r
library(dplyr)
#> 
#> Attaching package: ‘dplyr’
#> The following objects are masked from ‘package:stats’:
#> 
#>     filter, lag
#> The following objects are masked from ‘package:base’:
#> 
#>     intersect, setdiff, setequal, union

data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

df_All %>%
  dplyr::select(Diagnosis, age, AXL, Adiponectin) %>%
  Codebook_FormattedDictionary()


  

Variable1,2
```
