# Plot Missing Data

Show which measurements are missing for each record. By default, columns
follow the input row order. Set `facet_by = "Diagnosis"` to review
missingness separately by diagnosis, or supply `x_var` to organize the
plot by another variable.

## Usage

``` r
PlotMissingData(
  data,
  variables = NULL,
  HoverVars = NULL,
  x_var = NULL,
  facet_by = NULL,
  Relabel = TRUE,
  show_perc = TRUE,
  show_perc_var = TRUE,
  cluster = FALSE,
  DataFrame = lifecycle::deprecated(),
  Variables = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame.

- variables:

  Character vector of variables to visualize. If NULL, all columns
  except `HoverVars`, `x_var`, and `facet_by` are used.

- HoverVars:

  Optional character vector of columns to include in hover text. Useful
  for participant IDs, visit names, dates, sites, etc.

- x_var:

  Optional single column name to use for the x-axis. Numeric and date
  variables retain their original scale; categorical variables use a
  discrete axis. Missing x values are displayed as `"Missing"`.

- facet_by:

  Optional single column name used to create missingness panels. Missing
  facet values are displayed in a `"Missing"` panel.

- Relabel:

  Logical. If TRUE, variable labels are used when available.

- show_perc:

  Logical. If TRUE, overall missingness percentages are shown in the
  legend.

- show_perc_var:

  Logical. If TRUE, variable-specific missingness percentages are
  appended to y-axis labels.

- cluster:

  Logical. If TRUE, variables are clustered by missingness pattern.

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

## Value

A ggplot with one row per displayed variable. Inspect the pattern after
recoding missing-value codes with
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md).

## Reading the plot

- **Rows** show variables.

- **Columns** show records in input order within each panel.

- **Color** shows whether the value is missing.

- **Shape and size** are fixed for the tiles.

- **Missing cells**. Missing observations have their own color. A
  missing code such as 999 must first be converted to `NA`.

## References

The missing data plot was inspired by `naniar`.

Tierney N, Cook D (2023). Expanding Tidy Data Principles to Facilitate
Missing Data Exploration, Visualization and Assessment of Imputations.
Journal of Statistical Software, 105(7), 1-31.
[doi:10.18637/jss.v105.i07](https://doi.org/10.18637/jss.v105.i07)

## See also

[`AssessFeatureMissingness()`](https://rdastgh1.github.io/SciDataReportR/reference/AssessFeatureMissingness.md),
[`TransformFeatureMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/TransformFeatureMatrix.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

vars_Biomarkers <- c("Ferritin", "IL_6", "IL_8", "NT_proBNP", "tau", "Ab_42", "MMP7")
PlotMissingData(
  data = df_All, variables = vars_Biomarkers
)
```
