# Format leading-edge member identifiers

Combine the unique feature identifiers from a GSEA leading edge into a
single string for a results table.

## Usage

``` r
FeatureSet_FormatLeadingEdgeMembers(members)
```

## Arguments

- members:

  List of character vectors, one per pathway.

## Value

Unique identifiers in input order separated by semicolons.

## See also

[`FeatureSet_AnalyzeGSEA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeGSEA.md),
[`FeatureSet_AnalyzeORA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeORA.md)

## Examples

``` r
FeatureSet_FormatLeadingEdgeMembers(list(c("IL6", "TNF", "IL6"), c("CXCL8", "IL6")))
#> [1] "IL6; TNF"   "CXCL8; IL6"
```
