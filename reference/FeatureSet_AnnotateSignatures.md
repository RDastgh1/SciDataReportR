# Interpret component and latent factor loadings

Signs depend on fitted orientation. Contribution is the share of squared
loading magnitude within a column, not explained variance. Ranked tests
use all finite loadings and adjust separately per component.

## Usage

``` r
FeatureSet_AnnotateSignatures(
  object,
  collections = NULL,
  top_n = 10,
  selection = c("absolute", "per_sign"),
  direction = c("separate", "combined", "both"),
  min_loading = 0,
  min_contribution = 0,
  details = NULL,
  codebook = NULL,
  ranked = FALSE,
  gsea_args = list(),
  ...
)
```

## Arguments

- object:

  PCA or PEER fit with LoadingTable and Scores, a named matrix, or data
  frame with Variable and numeric columns.

- collections:

  Optional named sets for exploratory enrichment.

- top_n:

  Maximum loadings per component or per sign. Inf retains all.

- selection:

  Select largest absolute weights overall or by sign.

- direction:

  Test separate signs, combined, or both.

- min_loading, min_contribution:

  Inclusive absolute loading and contribution limits.

- details:

  Optional unique feature metadata keyed by Variable, including Effect
  for association plots, Module and Hub if available.

- codebook:

  Optional Variable and Label data.

- ranked:

  Also run GSEA for all loading vectors.

- gsea_args:

  Named settings for FeatureSet_AnalyzeGSEA.

- ...:

  Additional FeatureSet_AnalyzeORA settings.

## Value

AllLoadings, selected Loadings, Groups, Enrichment, Ranked,
SuggestedLabels, ExplainedVariance when supplied and Plots.

## References

When `ranked = TRUE`, the ranked enrichment analysis uses `fgsea`.

Korotkevich G, Sukhov V, Sergushichev A (2019). Fast gene set enrichment
analysis. bioRxiv. [doi:10.1101/060012](https://doi.org/10.1101/060012)

## See also

[`CreateFeatureEvidenceObj()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateFeatureEvidenceObj.md),
[`PlotFeatureEvidence()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureEvidence.md),
[`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md),
[`FeatureSet_AnalyzeORA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeORA.md)

## Examples

``` r
# Compare the contributions of ten lipoproteins across the retained components.
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Lipids <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
PCA <- PCA_CreateObject(df_All, variables = vars_Lipids, rotate = "varimax")
annotation <- FeatureSet_AnnotateSignatures(PCA, codebook = SampleVariableTypes)
annotation$Loadings
#> # A tibble: 50 × 8
#>    Component Variable        Label Loading Absolute  Rank Direction Contribution
#>    <chr>     <chr>           <chr>   <dbl>    <dbl> <int>     <dbl>        <dbl>
#>  1 RC1       Apolipoprotein… Apol…   0.872    0.872     1         1      0.184  
#>  2 RC1       Apolipoprotein… Apol…   0.860    0.860     2         1      0.179  
#>  3 RC1       Apolipoprotein… Apol…   0.852    0.852     3         1      0.175  
#>  4 RC1       Apolipoprotein… Apol…   0.813    0.813     4         1      0.160  
#>  5 RC1       Apolipoprotein… Apol…   0.743    0.743     5         1      0.133  
#>  6 RC1       Apolipoprotein… Apol…   0.622    0.622     6         1      0.0936 
#>  7 RC1       Apolipoprotein… Apol…   0.371    0.371     7         1      0.0333 
#>  8 RC1       Apolipoprotein… Apol…   0.320    0.320     8         1      0.0248 
#>  9 RC1       Lipoprotein_a   Lipo…   0.237    0.237     9         1      0.0136 
#> 10 RC1       Apolipoprotein… Apol…   0.109    0.109    10         1      0.00286
#> # ℹ 40 more rows
```
