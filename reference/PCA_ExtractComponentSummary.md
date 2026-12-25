# Extract PCA component summaries

List the variables with the largest absolute loadings for each component
from
[`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md).
The default cutoff is `abs(loading) >= 0.4`.

## Usage

``` r
PCA_ExtractComponentSummary(
  PCAObject,
  loading_threshold = 0.4,
  top_n = NULL,
  use_labels = TRUE,
  html_format = TRUE
)
```

## Arguments

- PCAObject:

  Output object from PCA_CreateObject().

- loading_threshold:

  Minimum absolute loading required for inclusion. Default is 0.4.

- top_n:

  Optional maximum number of contributors per component. If NULL, all
  contributors above threshold are retained.

- use_labels:

  Logical indicating whether variable labels should be used when
  available. Default TRUE.

- html_format:

  Logical indicating whether negative contributors should be formatted
  using red HTML text. Default TRUE.

## Value

A list containing:

- LongTable:

  A tidy tibble with one row per contributor.

- SummaryTable:

  A compact tibble with one row per component and comma-separated
  contributor summaries.

- SummaryTableLines:

  A compact tibble with one row per component and line-separated
  contributor summaries.

- FormattedSummaryTable:

  A formatted gt table with comma-separated contributors.

- FormattedSummaryTableLines:

  A formatted gt table with line-separated contributors.

## Details

`top_n` limits the number of variables shown per component after
applying the cutoff. Check the signs of the loadings when interpreting a
component. Variables with opposite signs contribute in opposite
directions. Set `html_format = TRUE` to show negative loadings in red.

## See also

[`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md),
[`PCA_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Project.md),
[`PCA_Plot()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Plot.md)

## Examples

``` r
# \donttest{
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Lipids <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
PCA <- PCA_CreateObject(df_All, variables = vars_Lipids, rotate = "varimax")

# Which lipoproteins appear in more than one component at a cutoff of 0.4?
PCA$LoadingHeatmap

summary_obj <- PCA_ExtractComponentSummary(PCA)

# One row per component, listing only the variables that drive it
summary_obj$FormattedSummaryTableLines


  

Component
```
