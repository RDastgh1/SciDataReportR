# Project observations into a fitted UMAP embedding

Place new observations on a previously fitted UMAP. Use the same
measurements and units as in the training data.

## Usage

``` r
UMAP_Project(data, UMAPInput, ReturnCombinedData = TRUE)
```

## Arguments

- data:

  New wide data frame containing all fitted measurements.

- UMAPInput:

  Fitted
  [`UMAP_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/UMAP_CreateObject.md)
  result.

- ReturnCombinedData:

  If TRUE, append scores to the original data in input order.
  Projections use the fitted score names. Excluded rows retain NA
  scores. If a column already exists, the score gets a suffix such as
  `_2`. See `ScoreNames`. FALSE leaves `CombinedData` NULL and keeps the
  scores and fitted model.

## Value

Aligned scores, plot, preprocessing and original model.

## References

[`uwot::umap_transform()`](https://jlmelville.github.io/uwot/reference/umap_transform.html)
projects new observations onto the fitted embedding.

Melville J (2025). uwot: The Uniform Manifold Approximation and
Projection (UMAP) Method for Dimensionality Reduction. R package version
0.2.4.
[doi:10.32614/CRAN.package.uwot](https://doi.org/10.32614/CRAN.package.uwot)

## See also

[`UMAP_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/UMAP_CreateObject.md),
[`PlotEmbedding()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotEmbedding.md)

## Examples

``` r
# \donttest{
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Panel <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
fit <- UMAP_CreateObject(df_All[-(1:10), ], variables = vars_Panel)
projected <- UMAP_Project(df_All[1:10, ], fit)
projected$Scores
#>         UMAP1      UMAP2
#> 1   2.4206195 -0.6801972
#> 2  -0.3563281 -0.8323380
#> 3   0.5798124 -0.3181333
#> 4  -3.4330955 -1.0550268
#> 5   5.0751748  0.9645404
#> 6   1.0155038  1.2414680
#> 7  -0.7609645 -1.9488716
#> 8   3.3573887  0.9325932
#> 9  -2.5628476 -0.2313741
#> 10  1.5895296 -1.6028581
# }
```
