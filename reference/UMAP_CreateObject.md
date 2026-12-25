# Fit UMAP or t-SNE to a wide feature matrix

Only the selected measurements determine inclusion. Excluded rows retain
missing coordinates. Use
[`UMAP_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/UMAP_Project.md)
only with a fitted UMAP model. For persistent UMAP models follow uwot's
save_uwot/load_uwot instructions. t-SNE is exploratory and does not
provide independent projection.

## Usage

``` r
UMAP_CreateObject(
  data,
  variables,
  n_neighbors = 15L,
  min_dist = 0.1,
  scale = TRUE,
  seed = 1L,
  MissingDataStrategy = c("complete_cases", "stop"),
  ReturnCombinedData = TRUE,
  VarsToReduce = lifecycle::deprecated()
)

TSNE_CreateObject(
  data,
  variables,
  perplexity = NULL,
  scale = TRUE,
  seed = 1L,
  MissingDataStrategy = c("complete_cases", "stop"),
  ReturnCombinedData = TRUE,
  VarsToReduce = lifecycle::deprecated()
)
```

## Arguments

- data:

  Wide data frame.

- variables:

  Numeric feature names. Ordered factors selected here use level ranks
  (1, 2, 3, ...).

- n_neighbors, min_dist:

  UMAP neighborhood size and minimum distance.

- scale:

  Standardize measurements before fitting.

- seed:

  Integer random seed.

- MissingDataStrategy:

  Exclude incomplete measurements or stop.

- ReturnCombinedData:

  If TRUE, append scores to the original data in input order. Excluded
  rows retain NA scores. Existing columns are preserved. New names
  receive suffixes such as `_2` on conflict. See `ScoreNames` for the
  final names. FALSE leaves `CombinedData` NULL and keeps the scores and
  fitted model.

- VarsToReduce:

  Deprecated. Use `variables`.

- perplexity:

  t-SNE perplexity. Defaults to at most 30, adapted to sample size.

## Value

Scores, CombinedData, Plot, Model, VarsUsed, ScaleParams and
Preprocessing.

## References

`UMAP_CreateObject()` uses
[`uwot::umap()`](https://jlmelville.github.io/uwot/reference/umap.html).
`TSNE_CreateObject()` uses
[`Rtsne::Rtsne()`](https://rdrr.io/pkg/Rtsne/man/Rtsne.html).

Melville J (2025). uwot: The Uniform Manifold Approximation and
Projection (UMAP) Method for Dimensionality Reduction. R package version
0.2.4.
[doi:10.32614/CRAN.package.uwot](https://doi.org/10.32614/CRAN.package.uwot)

Krijthe JH (2015). Rtsne: T-Distributed Stochastic Neighbor Embedding
using Barnes-Hut Implementation. R package version 0.17.
[doi:10.32614/CRAN.package.Rtsne](https://doi.org/10.32614/CRAN.package.Rtsne)

## See also

[`UMAP_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/UMAP_Project.md),
[`PlotEmbedding()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotEmbedding.md)

## Examples

``` r
# \donttest{
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Panel <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
fit <- UMAP_CreateObject(df_All, variables = vars_Panel)
head(fit$Scores)
#>        UMAP1       UMAP2
#> 1 -1.0771600  3.07867111
#> 2  0.4258443  1.00910963
#> 3  0.4137155 -0.07131039
#> 4  2.0654136 -2.90569114
#> 5 -3.3056518  3.86880077
#> 6 -1.2672059  0.53338541
PlotEmbedding(fit, group_var = "Diagnosis")

# t-SNE requires distinct measurement profiles
df_Unique <- df_All[!duplicated(df_All[vars_Panel]), ]
fit_tsne <- TSNE_CreateObject(df_Unique, variables = vars_Panel)
PlotEmbedding(fit_tsne, group_var = "Diagnosis")

# }
```
