# Create Summary Table

Summarize numeric variables and flag potential problems with missingness
or distribution shape. Use the default HTML table in a report or set
`Output = "data"` to filter the statistics and flags in R.

## Usage

``` r
CreateSummaryTable(
  data,
  variables = NULL,
  digits = 2,
  Relabel = TRUE,
  Ordinal = NULL,
  TreatOrdinalAs = "Continuous",
  ScrollBoxHeight = "700px",
  Data = lifecycle::deprecated(),
  Variables = lifecycle::deprecated(),
  numdecimals = lifecycle::deprecated(),
  Output = c("html", "data"),
  SkewnessThreshold = 10,
  KurtosisThreshold = 10,
  MissingThreshold = lifecycle::deprecated(),
  max_missing = 0.3
)
```

## Arguments

- data:

  The dataset containing the variables of interest.

- variables:

  A character vector specifying the variables for which summary
  statistics will be calculated.

- digits:

  Number of decimal places to round the summary statistics.

- Relabel:

  Logical, indicating whether to use variable labels as column headers.

- Ordinal:

  TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered
  factors.

- TreatOrdinalAs:

  How ordinal variables are handled. This numeric descriptive table
  accepts `"Continuous"` or `"Exclude"`.

- ScrollBoxHeight:

  Height of the scroll box for displaying the table.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

- numdecimals:

  **Deprecated** (since 19.15.0). Use `digits` instead.

- Output:

  Return a formatted HTML table (`"html"`) or a plain data frame
  (`"data"`).

- SkewnessThreshold, KurtosisThreshold:

  Absolute values above these thresholds are flagged. Kurtosis is excess
  kurtosis from
  [`summarytools::descr()`](https://rdrr.io/pkg/summarytools/man/descr.html),
  with 0 as the normal reference.

- MissingThreshold:

  Deprecated. Use `max_missing` (proportion missing). The old value is
  the percentage valid.

- max_missing:

  Flag a variable when the proportion missing exceeds this value. For
  example, 0.30 flags more than 30% missing. Rounding does not affect
  the flag.

## Value

A formatted HTML table, or a base data frame with one row per variable,
rounded statistics, display labels, and logical diagnostic flags.

## References

[`summarytools::descr()`](https://rdrr.io/pkg/summarytools/man/descr.html)
calculates the descriptive statistics. `kableExtra` formats the HTML
table.

Comtois D (2026). summarytools: Tools to Quickly and Neatly Summarize
Data. R package version 1.1.5.
[doi:10.32614/CRAN.package.summarytools](https://doi.org/10.32614/CRAN.package.summarytools)

Zhu H (2024). kableExtra: Construct Complex Table with 'kable' and Pipe
Syntax. R package version 1.4.0.
[doi:10.32614/CRAN.package.kableExtra](https://doi.org/10.32614/CRAN.package.kableExtra)

## See also

[`CreateStatisticsTable()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateStatisticsTable.md),
[`MakeTable1()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeTable1.md),
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md),
[`PlotCategoricalDistributions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCategoricalDistributions.md)

## Examples

``` r
library(dplyr)

data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

df_Summary <- CreateSummaryTable(
  data = df_All, variables = c("AXL", "Adiponectin", "tau"),
  Output = "data"
)
#> Warning: no DISPLAY variable so Tk is not available
df_Summary %>% dplyr::select(Variable, N, PctValid, FlagMissing)
#>      Variable   N PctValid FlagMissing
#> 1         AXL 333   100.00       FALSE
#> 2 Adiponectin 333   100.00       FALSE
#> 3         tau 233    69.97        TRUE
```
