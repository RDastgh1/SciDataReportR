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
#>         UMAP1       UMAP2
#> 1  -0.3890134  2.38404560
#> 2   0.5689315 -0.13393272
#> 3  -0.1302952  0.61334884
#> 4   2.3103328 -2.76785254
#> 5  -2.2529976  4.75227737
#> 6  -1.7259719  0.59066516
#> 7   2.0009012 -0.09097401
#> 8  -1.9470447  3.01636267
#> 9   0.9665304 -2.33105063
#> 10  0.7725461  1.99797785
# }
```
