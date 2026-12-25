# Create Summary Table using gtsummary

Summarize the selected variables with
[`gtsummary::tbl_summary()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_summary.html).
Use `TreatOrdinalAs` to specify how to summarize ordinal variables.

## Usage

``` r
MakeTable1(
  data,
  variables = NULL,
  TreatOrdinalAs = "Categorical",
  Relabel = TRUE,
  AutoDetectDistribution = lifecycle::deprecated(),
  IncludeMissing = "ifany",
  DataFrame = lifecycle::deprecated(),
  Variables = lifecycle::deprecated()
)
```

## Arguments

- data:

  The data frame to create the summary table from.

- variables:

  Optional. A character vector specifying the names of variables to
  include in the summary table. If NULL, all variables are included.

- TreatOrdinalAs:

  Character. Specifies how ordinal variables should be treated. Can be
  "Continuous", "Categorical", or "Both".

- Relabel:

  Logical; if TRUE (default), use attached variable labels.

- AutoDetectDistribution:

  Deprecated. This argument has no effect.

- IncludeMissing:

  Character matching gtsummary criteria. Can be "no", "ifany", or
  "always". Default is "ifany"

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

## Value

A summary table created using gtsummary.

## References

Sjoberg D, Whiting K, Curry M, Lavery J, Larmarange J (2021).
Reproducible Summary Tables with the gtsummary Package. The R Journal,
13(1), 570-580.
[doi:10.32614/RJ-2021-053](https://doi.org/10.32614/RJ-2021-053)

## See also

[`CreateStatisticsTable()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateStatisticsTable.md),
[`CreateSummaryTable()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateSummaryTable.md),
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)

# Attach labels and factor levels so the table is publication-ready
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

# A Table 1 across 16 mixed-type variables
vars <- c(
  "Diagnosis", "age", "sex", "Genotype", "AXL", "Adiponectin",
  "Alpha_1_Antitrypsin", "Alpha_2_Macroglobulin", "Apolipoprotein_A1",
  "Apolipoprotein_B", "C_Reactive_Protein", "Cortisol", "Cystatin_C",
  "Ferritin", "Insulin", "Leptin"
)

MakeTable1(df_All, variables = vars)


  

Characteristic
```
